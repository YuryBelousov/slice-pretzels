#include "pretzel_solver.hpp"

#include <limits>
#include <numeric>

/*
* This file implements the arithmetic routines used by solver<N> and the explicit
* specializations of brute_force() for N = 5 and N = 7. We solve the equations
*		s_2 = -2,	s_4 = 1					for N = 5,
*		s_2 = -3,	s_4 = 3,	s_6 = -1	for N = 7.
*
* Let N = 2m+1 and P(t) = product_i (t+q_i). The equations are equivalent to
*		P(t) - P(-t) = 2t(t^2-1)^m.
* Putting t = q_i and cancelling 2q_i, we obtain
*		product_{j != i} ((q_i+q_j)/2) = T_i^m,		T_i = (q_i^2-1)/4.
* In particular, if the middle absolute value is 2q+1, the smaller parameters
* come from divisors of (q(q+1))^m not exceeding 2q.
*
* In increasing order of absolute values the only possible signs are
*		+ - - + +		and		+ - - + + - - .
* In brute_force(), a,b,c,... are indices of the absolute values 2a+1,2b+1,...
* In build_parameters_5() and build_parameters_7() the arguments are the signed
* odd parameters themselves, as in the original implementation.
*/

namespace {
	using uint64 = std::uint64_t;
	using int128 = boost::multiprecision::int128_t;

	// --- Supplementary math functions ---
	// n <= max_middle_index. The product may require 78 bits.
	int128 triangular_product(int64 n) noexcept {
		return int128(n) * (n + 1);
	}

	// T is nonnegative. Keep the native remainder when T fits in 64 bits.
	uint64 positive_mod(const int128& T, uint64 k) noexcept {
		if (T <= std::numeric_limits<uint64>::max())
			return static_cast<uint64>(T) % k;
		return static_cast<uint64>(T % k);
	}

	// Both operands are residues in [0,k). Their product can require 80 bits.
	uint64 multiply_mod(uint64 a, uint64 b, uint64 k) noexcept {
		if (k <= (uint64(1) << 32))
			return (a * b) % k;
		return static_cast<uint64>((int128(a) * b) % k);
	}

	// Also used by the separate comparison program.
	[[maybe_unused]] bool coprime(int64 a, int64 b) noexcept {
		return std::gcd(a, b) == 1;
	}

	bool is_exact_division(const big_int& numerator, const big_int& denominator, big_int& quotient) noexcept {
		if (denominator == 0 || numerator % denominator != 0)
			return false;

		quotient = numerator / denominator;
		return true;
	}

	// Solve t^2 - sum * t + product = 0 for two distinct integers.
	bool solve_quadratic(const big_int& sum, const big_int& product, big_int& u, big_int& v) noexcept {
		const big_int D = sum * sum - 4 * product;
		if (D <= 0)
			return false;

		const big_int sqrt_D = boost::multiprecision::sqrt(D);
		if (sqrt_D * sqrt_D != D)
			return false;

		// D = sum^2 (mod 4), so sum and sqrt_D have the same parity.
		u = (sum - sqrt_D) / 2;
		v = (sum + sqrt_D) / 2;
		return true;
	}

	// We need (t-Z)(t+u)(t+v) with 0 < left < Z < right and 0 < u < v.
	// For t > 0 its sign is the sign of t-Z. Thus we can bisect in integers.
	bool solve_cubic(const big_int& sum, const big_int& pair_sum, const big_int& product,
		big_int left, big_int right, big_int& Z, big_int& u, big_int& v) noexcept {
		auto polynomial = [&](const big_int& t) -> big_int {
			return ((t - sum) * t + pair_sum) * t - product;
		};

		if (left >= right || polynomial(left) >= 0 || polynomial(right) <= 0)
			return false;

		while (right - left > 1) {
			Z = (left + right) / 2;
			const big_int value = polynomial(Z);
			if (value == 0)
				return solve_quadratic(Z - sum, product / Z, u, v) && u > 0;
			if (value < 0)
				left = Z;
			else
				right = Z;
		}
		return false;
	}

	// --- Possible half-sums ---
	// Each |q_i+q_j|/2 divides M(T_i), where
	// M(T) = (T / gcd(T,35)^(m-2)) * (T / gcd(T,12))^(m-1).
	// If p^e exactly divides T, the following function gives its exponent in M(T).
	template <int m>
	int max_exponent(int64 p, int e) noexcept {
		if (p == 2)
			return m * e - (m - 1) * std::min(e, 2);
		if (p == 3)
			return m * e - (m - 1);
		if (p == 5 || p == 7)
			return m * e - (m - 2);
		return m * e;
	}

	// All workers share the read-only sieve. To factor both q and q+1,
	// we need all primes up to and including floor(sqrt(max_middle_index+1)).
	template <int m>
	struct divisor_sieve {
		static constexpr uint32 limit = 1u << 20;
		static_assert(int64(limit) * limit > max_middle_index + 1);
		std::array<uint32, limit> smallest_prime{}, reduced{};
		std::vector<uint32> primes;

		divisor_sieve() {
			reduced[1] = 1;
			for (uint32 i = 2; i < limit; ++i) {
				if (smallest_prime[i] == 0) {
					primes.push_back(i);
					smallest_prime[i] = i;
					for (int64 j = int64(i) * i; j < limit; j += i)
						if (smallest_prime[j] == 0)
							smallest_prime[j] = i;
				}

				// Replace each p^e in i by the smallest p^k for which
				// max_exponent(p,k) >= e. Then i | M(T) iff reduced[i] | T.
				// Since k <= e, every intermediate product is at most i.
				const uint32 p = smallest_prime[i];
				uint32 j = i;
				int e = 0;
				do {
					j /= p;
					++e;
				} while (smallest_prime[j] == p);
				reduced[i] = p * reduced[j];
				for (int k = 1; max_exponent<m>(p, k) < e; ++k)
					reduced[i] *= p;
			}
		}

		int64 first_prime_divisor(int64 n) const noexcept {
			if (n < limit)
				return smallest_prime[n];
			for (uint32 p : primes) {
				if (int64(p) * p > n)
					break;
				if (n % p == 0)
					return p;
			}
			return n;
		}

		bool possible_divisor(const int128& T, int64 k) const noexcept {
			if (k < limit)
				return positive_mod(T, reduced[k]) == 0;

			// First test k | T^m. A nonzero remainder usually rejects k immediately.
			const uint64 t = positive_mod(T, k);
			if (t == 0)	// T divides M(T).
				return true;
			const uint64 square = multiply_mod(t, t, k);
			if (m == 2 ? square != 0 : multiply_mod(square, t, k) != 0)
				return false;

			// Now check the stronger condition k | M(T). Only T mod d is needed for the gcd.
			auto reduced_factor = [&](uint64 d) {
				const uint64 g = std::gcd(positive_mod(T, d), d);
				return positive_mod(T / g, k);
			};
			const uint64 factor = reduced_factor(12);
			uint64 residue = (m == 2 ? t : reduced_factor(35));
			for (int i = 1; i < m; ++i)
				residue = multiply_mod(residue, factor, k);
			return residue == 0;
		}
	};

	template <int m>
	struct divisor_list {
		std::vector<int64> values;
		size_t first;	// First divisor of the form b+c+1 (N=5) or a+d+1 (N=7).

		void find_divisors(int64 q, const divisor_sieve<m>& sieve) {
			const int64 limit = 2 * q;
			values.clear();
			values.push_back(1);

			// q and q+1 are coprime. No duplicate divisors are generated.
			for (int64 n : { q, q + 1 })
				while (n > 1) {
					const int64 p = sieve.first_prime_divisor(n);
					int e = 0;
					do {
						++e;
						n /= p;
					} while (n % p == 0);

					const int exponent = max_exponent<m>(p, e);
					const size_t count = values.size();
					int64 power = 1;
					for (int k = 1; k <= exponent && power <= limit / p; ++k) {
						power *= p;
						const int64 bound = limit / power;
						for (size_t i = 0; i < count; ++i)
							if (values[i] <= bound)
								values.push_back(power * values[i]);
					}
				}

			std::sort(values.begin(), values.end());
			first = std::upper_bound(values.begin(), values.end(), q + (m == 2 ? 2 : 1)) - values.begin();
		}
	};

	// --- Reconstruction for 5 blocks ---
	pretzel_params build_parameters_5(int64 a, int64 b, int64 c) {
		// a > 0, b,c < 0. Put D = (a+d)/2, E = (a+e)/2.
		// Then DE = K = A^2/p and D+E = a+H, where H = (K-2A+p)/z.
		const int64 x = -(a + b) / 2, y = -(a + c) / 2, z = -(b + c) / 2;
		const int128 A = triangular_product(a / 2), p = int128(x) * y;
		if (p > (A - 1) / 4)	// DE > a^2 > 4A.
			return {};

		big_int K, H, D, E;
		if (!is_exact_division(big_int(A) * A, p, K)
			|| !is_exact_division(K - 2 * A + p, z, H))
			return {};
		if (!solve_quadratic(a + H, K, D, E) || 2 * D - a <= -c)
			return {};

		pretzel_params result = { a, b, c, 2 * D - a, 2 * E - a };
		if (!is_solution<5>(result))
			return {};
		return result;
	}

	// --- Reconstruction for 7 blocks ---
	pretzel_params build_parameters_7(int64 a, int64 b, int64 c, int64 d) {
		// a,d > 0, b,c < 0. For the remaining signed entries e,f,g put
		// Z = (a+e)/2, u = -(a+f)/2, v = -(a+g)/2.
		const int64 x = -(a + b) / 2, y = -(a + c) / 2,
			z = -(b + c) / 2, r = (a + d) / 2, h = r - z;
		if (h <= 0)
			return {};

		// K = Zuv, H = Z-u-v-a < 0. Since z < r, we have
		// 0 < A+w < (d^2-1)/4. All larger products use big_int.
		// For d < 10^12, K <= A^3 < 2^234 and a negative numerator gives
		// |H| <= h*K < 2^274. Cubic evaluation stays below 2^828 in magnitude.
		// For integer roots Zuv = K, each final parameter is below 2^236
		// in magnitude, so the symmetric sums need at most 874 bits.
		const int128 A = triangular_product(a / 2), p = int128(x) * y,
			w = int128(z) * ((d - a) / 2) - p;
		big_int K, H;
		if (!is_exact_division(big_int(A) * A * A, big_int(p) * r, K))
			return {};

		const big_int num = 3 * big_int(A) * (A + w) + big_int(w) * w - h * K,
			den = big_int(z) * ((d + b) / 2) * ((d + c) / 2);
		if (num >= 0 || !is_exact_division(num, den, H))
			return {};

		// e < -f < -g implies r < Z < a-H and Z-a < u < v.
		const big_int pair_sum = (a - h) * H + 3 * big_int(A) + w;
		big_int Z, u, v;
		if (!solve_cubic(a + H, pair_sum, K, r, a - H, Z, u, v) || u <= Z - a)
			return {};

		pretzel_params result = { a, b, c, d, 2 * Z - a, -2 * u - a, -2 * v - a };
		if (!is_solution<7>(result))
			return {};
		return result;
	}
}

// --- solver<5> ---
template<>
void solver<5>::brute_force(int64 q) {
	static const divisor_sieve<2> sieve;
	thread_local divisor_list<2> list;
	list.find_divisors(q, sieve);
	const auto& divs = list.values;
	const int64 c = q;

	// At c the two divisors are z = b+c+1 and y = c-a.
	// As b increases, both ends of the interval for y move to the left.
	auto hi = divs.begin() + list.first, lo = hi;
	for (size_t j = list.first; j < divs.size(); ++j) {
		const int64 b = divs[j] - c - 1, gap = c - b;
		const int128 B = triangular_product(b);

		// 0 < x = b-a = y-gap < (2b+1)/9.
		const int64 max_y = gap + (2 * b + 1) / 9;
		if (j == list.first)
			hi = std::upper_bound(divs.begin(), hi, max_y);
		while (hi != divs.begin() && *(hi - 1) > max_y) --hi;
		lo = std::min(lo, hi);
		while (lo != divs.begin() && *(lo - 1) > gap) --lo;
		for (auto i = lo; i != hi; ++i) {
			const int64 x = *i - gap, a = b - x;
			if (sieve.possible_divisor(B, x))
				save_solution(build_parameters_5(2 * a + 1, -2 * b - 1, -2 * c - 1));
		}
	}
}

// --- solver<7> ---
template<>
void solver<7>::brute_force(int64 q) {
	static const divisor_sieve<3> sieve;
	thread_local divisor_list<3> list;
	list.find_divisors(q, sieve);
	const auto& divs = list.values;
	const int64 d = q;
	thread_local std::vector<int64> possible_x;

	// At d the three divisors are r = a+d+1, d-b and d-c.
	// Both gap and gap-max_x are nonincreasing functions of a.
	auto hi = divs.begin() + list.first, lo = hi;
	for (size_t j = list.first; j < divs.size(); ++j) {
		const int64 a = divs[j] - d - 1, gap = d - a;
		const int128 A = triangular_product(a);

		// Put x = b-a, y = c-a. We have x < y, x+y < gap and x < 3(2a+1)/40.
		const int64 max_x = std::min((gap - 1) / 2, 3 * (2 * a + 1) / 40);
		if (j == list.first)
			hi = std::lower_bound(divs.begin(), hi, gap);
		if (max_x == 0)
			continue;

		possible_x.clear();
		while (hi != divs.begin() && *(hi - 1) >= gap) --hi;
		lo = std::min(lo, hi);
		while (lo != divs.begin() && *(lo - 1) >= gap - max_x) --lo;
		for (auto i = lo; i != hi; ++i) {
			const int64 x = gap - *i;
			if (sieve.possible_divisor(A, x))
				possible_x.push_back(x);
		}
		if (possible_x.empty())
			continue;

		// The possible x's are stored in decreasing order. Scan the divisors
		// d-c = gap-y only once, even if several values of x have survived.
		const int64 min_x = possible_x.back();
		auto first = std::upper_bound(divs.begin(), hi, min_x),
			last = std::lower_bound(first, hi, gap - min_x);
		for (auto i = first; i != last; ++i) {
			const int64 y = gap - *i, c = a + y;
			if (!sieve.possible_divisor(A, y))
				continue;
			for (int64 x : possible_x)
				if (x < y && x < *i) {
					const int64 b = a + x;
					if (sieve.possible_divisor(triangular_product(b), b + c + 1))
						save_solution(build_parameters_7(2 * a + 1, -2 * b - 1, -2 * c - 1, 2 * d + 1));
				}
		}
	}
}

// The separate arithmetic benchmark includes this file and instantiates both classes itself.
#if !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ == 0
template class solver<5>;
template class solver<7>;
#endif
