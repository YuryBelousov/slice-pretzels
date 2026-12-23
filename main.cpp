#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <cmath>

#include "pretzel_solver.hpp"

using namespace std::chrono;

std::string time_string(milliseconds elapsed) {
	const auto millisec = elapsed.count(),
		days = millisec / 86'400'000,
		hours = (millisec / 3'600'000) % 24,
		mins = (millisec / 60'000) % 60;

	std::ostringstream os;
	if (days) os << days << " days ";
	if (hours) os << hours << " hours ";
	if (mins) os << mins << " min ";
	os << std::fixed << std::setprecision(3) << (millisec % 60'000) / 1000.0 << " sec";
	return os.str();
}

// Fit log(seconds per index) = log(A) + alpha * log(q).
// Keep only the running means and centered sums, weighted by the number of indices.
struct power_law_estimate {
	int64 processed = 0;
	double seconds = 0, speed = 0, alpha = 0;
	double mean_x = 0, mean_y = 0, xx = 0, xy = 0;
	size_t samples = 0;

	void update(int64 q_start, int64 done, double elapsed) {
		const double dt = elapsed - seconds, n = double(done - processed);
		// Refresh the displayed speed on every report. Fit only completed intervals.
		speed = dt > 0 ? n / dt : 0;
		// Collect short samples during the first minute, then smooth over a minute.
		if (dt < (seconds < 60 ? 10 : 60) || n <= 0)
			return;

		const double u = double(q_start + processed), v = double(q_start + done);
		// Mean of log(q) over [u,v). The first interval can span millions of indices.
		const double x = std::log(v) - 1 + (u / n) * std::log1p(n / u),
			y = -std::log(speed), dx = x - mean_x, weight = n / double(done);
		mean_x += weight * dx;
		mean_y += weight * (y - mean_y);
		xx += n * dx * (x - mean_x);
		xy += n * dx * (y - mean_y);
		processed = done;
		seconds = elapsed;
		++samples;

		// After a restart at large q, a small change in q gives a noisy slope.
		alpha = 0;
		if (samples >= 4 && processed >= q_start / 10 && xx > 0) {
			const double slope = xy / xx;
			// Fall back to the average for decreasing or superlinear cost estimates.
			if (slope > 0 && slope <= 1)
				alpha = slope;
		}
	}

	double time_left(int64 q_start, int64 done, int64 left, double elapsed) const {
		if (alpha == 0)
			return double(left) / (double(done) / elapsed);

		// Calibrate A to the actual elapsed time. The ratio of the two integrals
		// of A*q^alpha cancels A. Use log1p and expm1 for short remaining ranges.
		const double q = double(q_start + done), p = 1 + alpha;
		return elapsed * std::expm1(p * std::log1p(double(left) / q))
			/ -std::expm1(-p * std::log1p(double(done) / double(q_start)));
	}
};

// Store the last completely checked odd magnitude. Write the new value beside
// the previous file so a failed write cannot truncate the last good checkpoint.
void save_last_module(const std::string& file_name, int64 module) {
	const auto temp = file_name + ".tmp";
	std::ofstream out(temp, std::ios::trunc);
	out.exceptions(std::ios::failbit | std::ios::badbit);
	out << module << '\n';
	out.close();
	std::filesystem::rename(temp, file_name);
}

template <size_t N>
void find_pretzels(int64 module_start, int64 module_end,
	milliseconds update_interval = default_update_interval,
	size_t num_of_threads = std::thread::hardware_concurrency()) {
	const bool bounded = module_end >= 0;
	if (!bounded)
		module_end = max_module;
	if (module_start > max_module || module_end > max_module)
		throw std::out_of_range("The maximum supported middle magnitude is " + std::to_string(max_module) + ".");

	module_start = std::max<int64>(3, module_start);
	if (module_start % 2 == 0) ++module_start;
	if (module_end % 2 == 0) --module_end;
	if (module_start > module_end) {
		std::cout << "No odd moduli in the requested interval.\n";
		return;
	}

	// Keep one checkpoint per number of blocks in the working directory.
	const auto file_name = "slice_pretzel_" + std::to_string(N) + ".txt",
		checkpoint_base = "last_module_" + std::to_string(N),
		checkpoint = checkpoint_base + ".txt";

	// Read either previous name only until the first save under the new name.
	const auto previous = checkpoint_base + "_from_" + std::to_string(module_start);
	const auto original_start = module_start;
	int64 saved = module_start - 2;
	for (const auto& input_checkpoint : { checkpoint, previous + ".txt", previous + "(23.12.2026).txt" }) {
		if (!std::filesystem::exists(input_checkpoint))
			continue;
		std::ifstream in(input_checkpoint);
		if (!(in >> saved) || saved < 3 || saved > max_module
			|| saved % 2 == 0 || !(in >> std::ws).eof())
			throw std::runtime_error("Invalid checkpoint in " + input_checkpoint);
		if (!std::filesystem::is_regular_file(file_name))
			throw std::runtime_error("The checkpoint exists but " + file_name + " is missing.");
		// A later starting modulus takes precedence over an earlier checkpoint.
		saved = std::max(saved, module_start - 2);
		module_start = saved + 2;
		break;
	}

	num_of_threads = std::max<size_t>(1, num_of_threads);
	solver<N> slice_pretzel_founder(num_of_threads, file_name);
	if (module_start > module_end) {
		std::cout << "Already checked through " << module_end << ".\n";
		return;
	}

	const int64 q_start = module_start / 2, q_end = module_end / 2;
	std::cout << "Searching " << N << " blocks from " << module_start << " to " << module_end
		<< " (inclusive), using up to " << num_of_threads << " thread(s).\n"
		<< "Checkpoint file: " << checkpoint << std::endl;

	power_law_estimate estimate;
	const auto start_time = steady_clock::now();
	auto report = [&](const search_progress& status) {
		const auto elapsed = steady_clock::now() - start_time;
		const double seconds_passed = duration<double>(elapsed).count();
		const double speed = seconds_passed > 0 ? double(status.processed) / seconds_passed : 0;

		if (status.last_module > saved) {
			save_last_module(checkpoint, status.last_module);
			saved = status.last_module;
		}

		std::cout << (status.finished ? "Finished. " : "") << "Checked through: ";
		if (saved < original_start)
			std::cout << '-';
		else
			std::cout << saved;
		std::cout << ". Solutions found: " << status.solutions
			<< ". Working time: " << time_string(duration_cast<milliseconds>(elapsed));
		if (bounded && !status.finished && speed > 0) {
			const auto left = q_end - q_start + 1 - status.processed;
			estimate.update(q_start, status.processed, seconds_passed);
			const duration<double> average(double(left) / speed),
				eta(estimate.time_left(q_start, status.processed, left, seconds_passed));
			if (estimate.speed > 0)
				std::cout << ". Speed: " << std::fixed << std::setprecision(1) << estimate.speed << " indices/s";
			if (average < milliseconds::max())
				std::cout << ". ETA (average): " << time_string(duration_cast<milliseconds>(average));
			if (estimate.alpha > 0 && eta < milliseconds::max())
				std::cout << ". ETA (power, alpha=" << std::setprecision(3) << estimate.alpha << "): "
					<< time_string(duration_cast<milliseconds>(eta));
		}
		std::cout << std::endl;
	};

	slice_pretzel_founder.find_solutions(q_start, q_end, report, update_interval);
}

int main() {
	try {
		int64 q_start = 3, q_end = -1;
		std::cout << "Enter starting modulus (odd positive number, negative for 3): ";
		if (!(std::cin >> q_start))
			throw std::invalid_argument("Invalid starting modulus.");
		std::cout << "Enter ending modulus (negative to search up to " << max_module << "): ";
		if (!(std::cin >> q_end))
			throw std::invalid_argument("Invalid ending modulus.");

		// The optional third argument sets the update interval.
		find_pretzels<7>(q_start, q_end, 10s);
	}
	catch (const std::exception& e) {
		std::cerr << "Search stopped. " << e.what() << '\n';
		return 1;
	}
	return 0;
}
