#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>

#include "pretzel_solver.hpp"

using namespace std::chrono;

std::string time_passed_since(steady_clock::time_point start) noexcept {
	const auto millisec = duration_cast<milliseconds>(steady_clock::now() - start).count(),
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

int main() {	
	auto num_of_threads = std::thread::hardware_concurrency();
	solver<7> slice_pretzel_founder(num_of_threads, "slice_pretzel_7.txt");

	int q_start = 3, q_end = -1;
	std::cout << "Enter starting modulus (odd positive number): ";
	std::cin >> q_start;
	std::cout << "Enter ending modulus (negative value for infinite loop): ";
	std::cin >> q_end;

	// Ensure we start on an odd modulus
	if (q_start < 1) q_start = 1;
	if (q_start % 2 == 0) ++q_start;
	if (q_end % 2 == 0) --q_start;

	std::cout << std::string(30, '-') << "\nUsing " << num_of_threads << " thread(s).\n";
	if (q_end < 0)
		std::cout << "Searching moduli starting at " << q_start << " (no upper bound).\n\n";
	else
		std::cout << "Searching moduli from " << q_start << " to " << q_end << " (inclusive).\n\n";
	

	auto start_time = steady_clock::now(),
		last_time_update = steady_clock::now();

	for (int q = (q_start - 1) / 2; q_end < 0 || 2 * q + 1 <= q_end; ++q) {
		slice_pretzel_founder.find_solutions(q);
		if (steady_clock::now() - last_time_update > 5s) { // Status updates are printed at most once every 5 seconds.
			std::cout
				<< "Max module: " << 2 * q + 1
				<< ". Solutions found: " << slice_pretzel_founder.get_number_of_known_solutions()
				<< ". Working time: " << time_passed_since(last_time_update)
				<< " (" << time_passed_since(start_time) << " in total).\n";
			last_time_update = steady_clock::now();
		}
	}

	return 0;
}