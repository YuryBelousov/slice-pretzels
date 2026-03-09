# Brute-Force Search for Pretzel Knots with Trivial Alexander Polynomial

## Overview
This repository contains a C++20 program that searches for odd pretzel knots with trivial Alexander polynomial. The code accompanies the preprint ["Explicit Formulas for the Alexander Polynomial of Pretzel Knots"](https://arxiv.org/abs/2502.10370). More precisely, it searches for tuples of odd integers $(q_1,\dots,q_N)$ satisfying the following system of algebraic equations:

$$
s_{2k}(q_1,\dots,q_N)=(-1)^k \binom{(N-1)/2}{k},
\qquad 0 \le k \le \frac{N-1}{2},
$$

where $s_k$ denotes the $k$-th elementary symmetric polynomial. The code includes explicit search routines for pretzel knots with `N=5` and `N=7` twist parameters.

## Prerequisites
The program requires:
- a C++20-compatible compiler,
- multithreading support,
- Boost.Multiprecision.

## Source files
- **`main.cpp`**: command-line entry point; currently runs `solver<7>`.
- **`pretzel_solver.hpp`**: declaration of the solver template and shared infrastructure.
- **`pretzel_solver.cpp`**: arithmetic routines and explicit search implementations for `N = 5` and `N = 7`.

## To run the program
```sh
g++ -std=c++20 -O2 -pthread main.cpp pretzel_solver.cpp -o pretzel_solver
./pretzel_solver
```

The program asks for a starting and ending modulus, prints progress updates during the search, and appends newly found solutions to an output file. In the current setup, the output file is `slice_pretzel_7.txt`.

## Results
For `N=5`, we searched through all tuples where the three smallest absolute values of the parameters do not exceed `100001` and found 38 solutions. They are listed in `slice_pretzel_5.txt`. For `N=7`, we searched through all tuples where the four smallest absolute values of the parameters do not exceed `5001` and found no solutions.


## Implementation notes
The mathematical details of the search are given in the comments of the corresponding source file, mainly `pretzel_solver.cpp`.