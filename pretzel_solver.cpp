#include "pretzel_solver.hpp"

/*
* This file implements the arithmetic routines used by `solver<N>` and the explicit
* specializations of `brute_force()` for N = 5 and N = 7. Specifically, it searches
* for tuples of odd integers (q_1,...,q_N) that satisfy the following system of
* equations (where s_k is the k-th elementary symmetric polynomial):
* for N = 5
* 		s_2 = -2,	s_4 = 1;
* for N = 7
* 		s_2 = -3,	s_4 = 3,	s_6 = -1.
*
* The search is organized by fixing the middle absolute value in a normalized tuple and then
* enumerating only the smaller parameters. The remaining parameters are recovered from the
* symmetric equations above.
* 
* 
*			ALGORITHM DESCRIPTION FOR N = 5
* 
* For N = 5, write the solution as (a, b, c, d, e), where a, b, c are chosen first.
* Let
*		x_1 = a + b + c,	x_2 = ab + ac + bc,		x_3 = abc.
* If we denote
* 		y_1 = d + e,	y_2 = de,
* then the conditions s_2(a,b,c,d,e) = -2 and s_4(a,b,c,d,e) = 1 become
*		x_2 + x_1 y_1 + y_2 = -2,
*		x_3 y_1 + x_2 y_2 = 1.
* This is a linear system in the unknowns y_1 and y_2. Solving it gives
*		y_1 = (x_2 + 1)^2 / (x_3 - x_1 x_2),
*		y_2 = -2 - x_2 - x_1 y_1.
* Therefore d and e must be the roots of
*		t^2 - y_1 t + y_2 = 0.
* 
* 
*			ALGORITHM DESCRIPTION FOR N = 7
* 
* For N = 7, write the solution as (a, b, c, d, u, v, w), where a, b, c, d are chosen
* first and u, v, w are the remaining unknown parameters. Let
*		x_1,	x_2,	x_3,	x_4
* be the elementary symmetric polynomials in a, b, c, d, and let
*		y_1, 	y_2,	y_3
* be the elementary symmetric polynomials in u, v, w.
* The conditions s_2 = -3, s_4 = 3, s_6 = -1, become
*		x_2 + x_1 y_1 + y_2 = -3,
*		x_4 + x_3 y_1 + x_2 y_2 + x_1 y_3 = 3,
*		x_4 y_2 + x_3 y_3 = -1.
* This is a linear system in y_1, y_2, y_3. The formulas in `build_parameters_7()`
* are exactly the explicit solution of that system.
* Once y_1, y_2, y_3 are known, the unknown parameters u, v, w must be the roots of
*		t^3 - y_1 t^2 + y_2 t - y_3 = 0.
* Since this is a monic cubic with integer coefficients, every integral root divides y_3.
* The code therefore searches among the odd divisors of |y_3| (excluding +/-1). After
* one root is found, the cubic is factored into a linear term and a quadratic term, and
* the remaining two roots are obtained from that quadratic.
*/


// --- Supplementary math functions ---
bool is_perfect_square(const big_int& x, big_int& root_out) noexcept {
	if (x < 0) 
		return false;

	const big_int sqrt_x = boost::multiprecision::sqrt(x);
	if (sqrt_x * sqrt_x != x)
		return false;

	root_out = sqrt_x;
	return true;
}

bool is_exact_division(const big_int& numerator, const big_int& denominator, big_int& quotient) noexcept {
	if (denominator == 0 || numerator % denominator != 0)
		return false;

	quotient = numerator / denominator;
	return true;
}

bool coprime(int a, int b) noexcept {
	return std::gcd(a, b) == 1;
}


// --- solver<5> ---
pretzel_params build_parameters_5(int a, int b, int c) noexcept {
	// Elementary symmetric polynomials in a, b, c.
	const big_int x_1 = a + b + c,
		x_2 = (big_int)a * (b + c) + (big_int)b * c,
		x_3 = (big_int)a * b * c;

	const big_int denom = x_3 - x_1 * x_2,
		num = (x_2 + 1) * (x_2 + 1);
	big_int qout;

	if (!is_exact_division(num, denom, qout))
		return {};

	const big_int y = -2 - x_2 - x_1 * qout,
		cubic_discriminant = qout * qout - 4 * y;
	big_int sqrt_delta;

	if (!is_perfect_square(cubic_discriminant, sqrt_delta))
		return {};

	big_int num_d = qout - sqrt_delta,
		num_e = qout + sqrt_delta;

	big_int d, e;

	// All parameters must be odd integers.
	if (!is_exact_division(num_d, 2, d) || is_exact_division(d, 2, num_d)
		|| !is_exact_division(num_e, 2, e) || is_exact_division(e, 2, num_e))
		return {};

	return { a, b, c, d, e };
}

template<>
void solver<5>::brute_force(int a_start, int a_end, int q) {
	q = 2 * q + 1;
	for (int a = 2 * a_start + 1; a < 2 * a_end + 1; a += 2)
		if (coprime(a, q))
			for (int b = a + 2; b < q; b += 2)
				if (coprime(a, b) && coprime(b, q)) {
					save_solution(build_parameters_5(a, +b, +q));
					save_solution(build_parameters_5(a, +b, -q));
					save_solution(build_parameters_5(a, -b, +q));
					save_solution(build_parameters_5(a, -b, -q));	// In practice, every solution found comes from one of these sign patterns.
				}
				
}

// --- solver<7> ---
bool try_root(const big_int& root_1, const big_int& a, const big_int& b, const big_int& c, pretzel_params& answer) noexcept {
	// Check whether root_1 is a root of x^3 - a * x^2 + b * x - c.
	if (((root_1 - a) * root_1 + b) * root_1 - c != 0)
		return false;
	
	// After factoring out (x - root_1), the remaining quadratic is x^2 + q_ * x + q_0.
	const big_int q_1 = root_1 - a,
		q_0 = b - a * root_1 + root_1 * root_1,
		D = q_1 * q_1 - 4 * q_0;	// The discriminant of the quadratic equation.
	big_int sqrt_D = 0;

	if (D < 0 || !is_perfect_square(D, sqrt_D))
		return false;

	const big_int root_2 = (-q_1 + sqrt_D) / 2,
		root_3 = (-q_1 - sqrt_D) / 2;

	answer = { root_1, root_2, root_3 };
	return true;
}

pretzel_params solve_cubic(const big_int& a, const big_int& b, const big_int& c) noexcept {
	const big_int cubic_discriminant = a * (18 * b * c + a * (b * b - 4 * a * c)) - 4 * b * b * b - 27 * c * c;
	if (cubic_discriminant <= 0)
		return{};
	pretzel_params answer;

	if (try_root(1, a, b, c, answer))	// We are interested in irreducible solutions only.
		return {};

	// We search for integer solutions of the cubic looking through all the divisors of с.
	// For huge c this is very slow.
	big_int c_abs = c > 0 ? c : -c;
	for (big_int d = 3; d * d <= c_abs; d += 2)
		if (c_abs % d == 0) {
			if (try_root(d, a, b, c, answer) || try_root(-d, a, b, c, answer))
				return answer;
			if (d * d != c_abs) {
				big_int mb_root = (c_abs / d);
				if (try_root(mb_root, a, b, c, answer) || try_root(-mb_root, a, b, c, answer))
					return answer;
			}
		}
	return {};
}

pretzel_params build_parameters_7(int a, int b, int c, int d) noexcept {
	const int ab = a * b, cd = c * d;

	// Elementary symmetric polynomials in a, b, c, d.
	const big_int x_1 = a + b + c + d, 
		x_2 = ab + a * c + a * d + b * c + b * d + cd,
		x_3 = (big_int)ab * (c + d) + (big_int)cd * (a + b),
		x_4 = ab * (big_int)cd,
		den = -x_1 * x_2 * x_3 + x_3 * x_3 + x_1 * x_1 * x_4;

	big_int y1, y2, y3;

	if (!is_exact_division(x_1 + (3 + x_2 * (3 + x_2)) * x_3 - (x_1 * (3 + x_2) + x_3) * x_4, den, y1))
		return {};
	if (!is_exact_division(x_1 * x_1 + (3 + x_2) * x_3 * x_3 - x_1 * x_3 * (-3 + x_4), -den, y2))
		return {};
	if (!is_exact_division(x_3 * (-1 + (3 + x_2) * x_4) + x_1 * (x_2 - (-3 + x_4) * x_4), den, y3))
		return {};

	pretzel_params result = solve_cubic(y1, y2, y3);
	if (!result.empty()) {
		for (const auto& e : result)
			if (e % 2 == 0)
				return {};

		result.push_back(a);
		result.push_back(b);
		result.push_back(c);
		result.push_back(d);

		return result;
	}
	return {};
}

template<>
void solver<7>::brute_force(int a_start, int a_end, int q) {
	q = 2 * q + 1;
	for (int a = 2 * a_start + 1; a < 2 * a_end + 1; a += 2) {
		if (coprime(a, q))
			for (int b = a + 2; b < q; b += 2) {
				if (coprime(a, b) && coprime(q, b))
					for (int c = b + 2; c < q; c += 2) {
						if (coprime(a, c) && coprime(c, b) && coprime(c, q)) {
							save_solution(build_parameters_7(a, +b, +c, +q));
							save_solution(build_parameters_7(a, +b, +c, -q));
							save_solution(build_parameters_7(a, +b, -c, +q));
							save_solution(build_parameters_7(a, +b, -c, -q));
							save_solution(build_parameters_7(a, -b, +c, +q));
							save_solution(build_parameters_7(a, -b, +c, -q));
							save_solution(build_parameters_7(a, -b, -c, +q));
							save_solution(build_parameters_7(a, -b, -c, -q));
						}
					}
			}
	}
}