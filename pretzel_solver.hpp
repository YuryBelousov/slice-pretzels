#pragma once
#include <algorithm>
#include <cstddef>
#include <set>
#include <string>
#include <vector>
#include <utility>

#include <atomic>
#include <barrier>
#include <mutex>
#include <thread>

#include <filesystem>
#include <fstream>

#include "boost/multiprecision/cpp_int.hpp"

/*
* This file defines the class template `solver<N>`, which searches for odd pretzel knots with
* trivial Alexander polynomial, where `N` is the number of twists. Equivalently, it searches
* for solutions of the system
*		s_{2k}(q_1, ..., q_N) = (-1)^k * binomial((N - 1)/2, k),	for 0 <= k <= (N - 1)/2,
* where s_k denotes the k-th elementary symmetric polynomial.
*
* The class keeps all known solutions in memory, saves them to a text file, and performs the
* search in parallel using a fixed pool of worker threads. The concrete brute-force step is
* provided by specializations of `brute_force()`. Currently, specializations are provided for
* N = 5 and N = 7.
*
* Solutions are stored in normalized form, namely as tuples (q_1, q_2, ..., q_N) satisfying
*		1 < q_1 < |q_2| < |q_3| < ... < |q_N|.
* 
* The main class methods are:
*	- void find_solutions(int q):
*		Searches for solutions among all normalized tuples such that |q_{(N+1)/2}| = 2q + 1.
*	- size_t get_number_of_known_solutions() const:
*		Returns the number of solutions found so far.
*/

using big_int = boost::multiprecision::int1024_t;
using atom_int = std::atomic<int>;
using pretzel_params = std::vector<big_int>;

template <size_t NUMBER_OF_TWISTS>
class solver {
private:
	std::string file_name_with_solutions;
	std::mutex out_mutex;
	std::set<pretzel_params> all_pretzels;

	size_t num_of_threads;
	std::vector<std::jthread> workers;
	std::barrier<> start;		// Releases workers when a new search begins.
	std::barrier<> done;		// Waits until all workers finish the current search.
	atom_int current_q;			// Current value of q processed by worker threads.
	atom_int next_a;			// Next value of a to claim from the shared work queue.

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

	// Store a solution if it is new, and append it to the output file.
	void save_solution(pretzel_params&& pretzel) {
		if (!pretzel.empty()) {
			normalize_solution(pretzel);
			if (pretzel[0] == 1)
				return;
			std::scoped_lock lock(out_mutex);

			auto [it, inserted] = all_pretzels.emplace(std::move(pretzel));
			if (!inserted) 
				return;

			std::ofstream file_out(file_name_with_solutions, std::ios::app);
			for (const auto& x : *it) 
				file_out << x << ' ';
			file_out << '\n';
		}
	}

	void work_for_thread(int q) {
		while (true) {
			int a = next_a.fetch_add(1, std::memory_order_relaxed);
			if (a >= q + 1)
				break;
			brute_force(a, a + 1, q);
		}
	}

	// Specialized for NUMBER_OF_TWISTS = 5 and 7 in pretzel_solver.cpp.
	void brute_force(int a_start, int a_end, int q) = delete;

	
public:
	solver(size_t num_of_threads_, const std::string& file_name) 
		: file_name_with_solutions(file_name), 
		num_of_threads(std::max<size_t>(1, num_of_threads_)),
		start(static_cast<std::ptrdiff_t>(num_of_threads + 1)),
		done(static_cast<std::ptrdiff_t>(num_of_threads + 1)), current_q(0),
		next_a (1){
		const std::filesystem::path path(file_name_with_solutions);

		// If the file does not exist, create an empty one.
		if (!std::filesystem::exists(path))
			std::ofstream out(file_name_with_solutions, std::ios::out);
		else {
			// If the file exists, load already-known solutions.
			std::ifstream in(file_name_with_solutions, std::ios::in);
			pretzel_params one_solution;
			for (big_int x = 0; in >> x; ) {
				one_solution.push_back(x);
				if (one_solution.size() == NUMBER_OF_TWISTS) {
					all_pretzels.insert(one_solution);
					one_solution.clear();
				}
			}
		}
		// Create thread pool.
		workers.reserve(num_of_threads);
		for (size_t k = 0; k < num_of_threads; ++k) {
			workers.emplace_back([this](std::stop_token stopper) {
				while (true) {
					start.arrive_and_wait();
					if (stopper.stop_requested())
						break;

					work_for_thread(current_q.load(std::memory_order_acquire));
					done.arrive_and_wait();
				}
				});
		}
	}

	~solver() {
		for (auto& t : workers) 
			t.request_stop();
		start.arrive_and_wait();
	}

	// Main solver function. See the description above.
	void find_solutions(int q) {
		next_a.store(1, std::memory_order_relaxed);
		current_q.store(q, std::memory_order_release);

		start.arrive_and_wait();
		done.arrive_and_wait();
	}

	size_t get_number_of_known_solutions() const noexcept {
		return all_pretzels.size();
	}
};

template<>
void solver<5>::brute_force(int a_start, int a_end, int q);

template<>
void solver<7>::brute_force(int a_start, int a_end, int q);

extern template class solver<5>;
extern template class solver<7>;