#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <chrono>
#include <exception>
#include <functional>
#include <stdexcept>
#include <set>
#include <string>
#include <vector>
#include <utility>

#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>

#include <filesystem>
#include <fstream>
#include <sstream>

#include "boost/multiprecision/cpp_int.hpp"

/*
* This file defines the class template `solver<N>`, which searches for odd pretzel knots with
* trivial Alexander polynomial, where `N` is the number of twists. Equivalently, it searches
* for solutions of the system
*		s_{2k}(q_1, ..., q_N) = (-1)^k * binomial((N - 1)/2, k),	for 0 <= k <= (N - 1)/2,
* where s_k denotes the k-th elementary symmetric polynomial.
*
* The class keeps all known solutions in memory, saves them to a text file, and performs the
* search in parallel. Each worker takes a short interval of middle indices q,
* then calls brute_force(q) for each index. The specializations for 5 and 7
* twist blocks are defined in pretzel_solver.cpp.
*
* Solutions are stored in normalized form, namely as tuples (q_1, q_2, ..., q_N) satisfying
*		1 < q_1 < |q_2| < |q_3| < ... < |q_N|.
*
* The main class methods are:
*	- void find_solutions(int64 q_start, int64 q_end, ...):
*		Searches the inclusive range of indices. The calling thread reports
*		progress at the requested interval and once more at completion.
*	- void find_solutions(int64 q):
*		Searches for solutions among all normalized tuples such that |q_{(N+1)/2}| = 2q + 1.
*	- size_t get_number_of_known_solutions() const:
*		Returns the number of solutions found so far.
*/

using big_int = boost::multiprecision::int1024_t;
using int64 = std::int64_t;
using uint32 = std::uint32_t;
using pretzel_params = std::vector<big_int>;

// The middle magnitude is 2q+1. An even upper bound ends at the preceding odd value.
inline constexpr int64 max_module = 1'000'000'000'000;
inline constexpr int64 max_middle_index = (max_module - 1) / 2;
inline constexpr auto default_update_interval = std::chrono::seconds(5);

struct search_progress {
	int64 last_module;		// Every odd magnitude from the start through this one is checked.
	int64 processed;		// Includes completed work beyond last_module.
	size_t solutions;
	bool finished;
};

// Check both newly found and previously saved rows against the original equations.
template <size_t N>
bool is_solution(const pretzel_params& pretzel) noexcept {
	if (pretzel.size() != N || pretzel.front() <= 1)
		return false;

	std::array<big_int, N + 1> s{};
	s[0] = 1;
	big_int previous = 1;
	for (size_t i = 0; i < N; ++i) {
		const auto& q = pretzel[i];
		if (q % 2 == 0 || boost::multiprecision::abs(q) <= previous)
			return false;
		previous = boost::multiprecision::abs(q);
		for (size_t j = i + 1; j > 0; --j)
			s[j] += q * s[j - 1];
	}

	if constexpr (N == 5)
		return s[2] == -2 && s[4] == 1;
	else
		return s[2] == -3 && s[4] == 3 && s[6] == -1;
}

template <size_t NUMBER_OF_TWISTS>
class solver {
private:
	std::string file_name_with_solutions;
	mutable std::mutex out_mutex;
	std::set<pretzel_params> all_pretzels;
	bool needs_newline = false;

	size_t num_of_threads;

private:
	// Normalize solution before storing (see description above).
	void normalize_solution(pretzel_params& pretzel) const noexcept {
		std::sort(pretzel.begin(), pretzel.end(), [](const big_int& a, const big_int& b) {
			return boost::multiprecision::abs(a) < boost::multiprecision::abs(b);
			});
		if (pretzel[0] < 0)	// We assume q_1 > 0.
			for (auto& elt : pretzel)
				elt *= -1;
	}

	// A worker can advance its position only after the row has been written.
	void save_solution(pretzel_params&& pretzel) {
		if (pretzel.empty())
			return;
		normalize_solution(pretzel);
		if (pretzel[0] == 1)
			return;

		std::scoped_lock lock(out_mutex);
		auto [it, inserted] = all_pretzels.emplace(std::move(pretzel));
		if (!inserted)
			return;

		try {
			std::ofstream out(file_name_with_solutions, std::ios::app);
			out.exceptions(std::ios::failbit | std::ios::badbit);
			if (needs_newline)
				out << '\n';
			for (const auto& x : *it)
				out << x << ' ';
			out << '\n';
			out.close();
			needs_newline = false;
		}
		catch (...) {
			all_pretzels.erase(it);
			throw;
		}
	}

	// Specialized for NUMBER_OF_TWISTS = 5 and 7 in pretzel_solver.cpp.
	void brute_force(int64 q) = delete;

public:
	solver(size_t num_of_threads_, const std::string& file_name)
		: file_name_with_solutions(file_name),
		num_of_threads(std::max<size_t>(1, num_of_threads_)) {
		if (!std::filesystem::exists(file_name)) {
			std::ofstream out(file_name);
			if (!out)
				throw std::runtime_error("Cannot create " + file_name);
			return;
		}

		// Read one solution per line. A broken last row must never shift
		// the parameters of all the solutions appended after a restart.
		std::ifstream in(file_name);
		if (!in)
			throw std::runtime_error("Cannot open " + file_name);
		for (std::string line; std::getline(in, line); ) {
			needs_newline = in.eof();	// A valid final row may lack a line break.
			std::istringstream row(line);
			if ((row >> std::ws).eof())
				continue;
			pretzel_params pretzel(NUMBER_OF_TWISTS);
			for (auto& x : pretzel)
				if (!(row >> x))
					throw std::runtime_error("Incomplete solution in " + file_name);
			if (!(row >> std::ws).eof())
				throw std::runtime_error("Unexpected data in " + file_name);
			normalize_solution(pretzel);
			if (!is_solution<NUMBER_OF_TWISTS>(pretzel))
				throw std::runtime_error("Invalid solution in " + file_name);
			all_pretzels.insert(std::move(pretzel));
		}
		if (in.bad())
			throw std::runtime_error("Cannot read " + file_name);
	}

	void find_solutions(int64 q) {
		find_solutions(q, q);
	}

	void find_solutions(int64 q_start, int64 q_end,
		const std::function<void(const search_progress&)>& report = {},
		std::chrono::milliseconds update_interval = default_update_interval) {
		if (q_start < 0 || q_start > q_end)
			throw std::invalid_argument("Invalid range of middle indices.");
		if (q_end > max_middle_index)
			throw std::out_of_range("The maximum supported middle index is " + std::to_string(max_middle_index) + ".");
		if (update_interval.count() <= 0)
			throw std::invalid_argument("The update interval must be positive.");

		// Claim blocks of indices. The exclusive end is also the position of a finished worker.
		constexpr int64 step = 16;
		const int64 end = q_end + 1, blocks = (end - q_start + step - 1) / step;
		const size_t count = std::cmp_less(blocks, num_of_threads) ? size_t(blocks) : num_of_threads;
		std::atomic<int64> next_block(0), processed(0);
		std::vector<std::atomic<int64>> current_q(count);
		for (auto& q : current_q)
			q.store(q_start, std::memory_order_relaxed);

		std::condition_variable done;
		size_t remaining = count;
		std::exception_ptr error;

		auto work_for_thread = [&](size_t id) {
			try {
				while (true) {
					const auto block = next_block.fetch_add(1, std::memory_order_relaxed);
					if (block >= blocks)
						break;

					// Keep the previous position until the next block is claimed.
					// Each position only increases, even between two claims.
					const int64 begin = q_start + block * step, stop = std::min(begin + step, end);
					current_q[id].store(begin, std::memory_order_release);
					for (int64 q = begin; q < stop; ++q)
						brute_force(q);
					processed.fetch_add(stop - begin, std::memory_order_relaxed);
				}
				current_q[id].store(end, std::memory_order_release);
			}
			catch (...) {
				std::scoped_lock lock(out_mutex);
				if (!error)
					error = std::current_exception();
				next_block.store(blocks, std::memory_order_relaxed);
			}

			std::scoped_lock lock(out_mutex);
			if (--remaining == 0)
				done.notify_one();
		};

		std::vector<std::jthread> workers;
		workers.reserve(count);
		try {
			for (size_t id = 0; id < count; ++id)
				workers.emplace_back(work_for_thread, id);

			// The calling thread handles progress. Wake immediately on completion.
			std::unique_lock lock(out_mutex);
			while (true) {
				if (report)
					done.wait_for(lock, update_interval, [&]() { return remaining == 0; });
				else
					done.wait(lock, [&]() { return remaining == 0; });
				if (error)
					std::rethrow_exception(error);
				if (!report)
					break;

				int64 min_q = end;
				for (const auto& q : current_q)
					min_q = std::min(min_q, q.load(std::memory_order_acquire));

				const search_progress status = { 2 * min_q - 1, processed.load(),
					all_pretzels.size(), remaining == 0 };
				lock.unlock();
				report(status);
				if (status.finished)
					break;
				lock.lock();
			}
		}
		catch (...) {
			// Stop issuing work if thread creation or checkpoint output failed.
			next_block.store(blocks, std::memory_order_relaxed);
			throw;
		}
		// The local jthreads join before their shared state is destroyed.
	}

	size_t get_number_of_known_solutions() const {
		std::scoped_lock lock(out_mutex);
		return all_pretzels.size();
	}
};

template<>
void solver<5>::brute_force(int64 q);

template<>
void solver<7>::brute_force(int64 q);

extern template class solver<5>;
extern template class solver<7>;
