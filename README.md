# Brute-Force Search for Pretzel Knots with Trivial Alexander Polynomial

## Overview
This repository contains a C++20 program that searches for odd pretzel knots with trivial Alexander polynomial. The code accompanies the paper ["Explicit Formulae for the Alexander Polynomial of Pretzel Knots"](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/abs/explicit-formulae-for-the-alexander-polynomial-of-pretzel-knots/CF8830B1985DB571F60396C7608FE057) (link to [arXiv version](https://arxiv.org/abs/2502.10370)). More precisely, it searches for tuples of odd integers $(q_1,\dots,q_N)$ satisfying the following system of algebraic equations:

$$
s_{2k}(q_1,\dots,q_N)=(-1)^k \binom{(N-1)/2}{k},
\qquad 0 \le k \le \frac{N-1}{2},
$$

where $s_k$ denotes the $k$-th elementary symmetric polynomial. The program supports $N=5$ and $N=7$.

We exclude parameters of absolute value 1 and count solutions up to permutation and simultaneous negation of all parameters. We search for normalized tuples satisfying

$$
1 < q_1 < |q_2| < \dots < |q_N|.
$$

## Prerequisites
The program requires a C++20 compiler with multithreading support and the Boost.Multiprecision headers.

## Source files
- `main.cpp` reads the bounds and reports progress.
- `pretzel_solver.hpp` defines the solver template and manages parallel execution.
- `pretzel_solver.cpp` implements the arithmetic and search routines for five and seven blocks.

## To run the program
```sh
g++ -std=c++20 -O2 -pthread main.cpp pretzel_solver.cpp -o pretzel_solver
./pretzel_solver
```

The program asks for the starting and ending values of the middle modulus $|q_{(N+1)/2}|$. Both bounds are inclusive. A negative start selects 3. A negative end selects the maximum supported bound of `1 000 000 000 000`. Since only odd moduli are checked, the last possible modulus is `999 999 999 999`.

By default, the program searches for seven-block tuples and appends new solutions to `slice_pretzel_7.txt`. For five blocks, change `find_pretzels<7>` to `find_pretzels<5>` in `main.cpp` and recompile. The output file is then `slice_pretzel_5.txt`.

All searches, including open-ended ones, use `last_module_5.txt` or `last_module_7.txt` to resume, but the saved value does not guarantee that every smaller modulus was checked.

To reproduce the results, run the executable from an empty working directory and enter `3` and `4294967295` as the bounds.

## Results
For $N=5$, we found 68 normalized tuples with $|q_3| \le 4\,294\,967\,295$. They are listed in [`slice_pretzel_5.txt`](slice_pretzel_5.txt). For $N=7$, we found no normalized tuples with $|q_4| \le 4\,294\,967\,295$.

## Implementation notes
The mathematical details of the search are given in the comments of the corresponding source file, mainly `pretzel_solver.cpp`.
