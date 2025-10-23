## Overview
The benchmarking compared three algorithms across increasing matrix sizes:
- **Standard Matrix Multiplication**: classic algorithm with O(n^3) time complexity.
- **Strassen's Algorithm**: a divide-and-conquer method with a time complexity of O(n^2.807).
- **Hybrid Strassen Algorithm** — a variant that switches between Strassen (for larger matrices) and standard multiplication (for smaller matrices) depending on the matrix size threshold.

## Findings:
In summary: the optimal size matrix where you should switch between Strassen and conventional multiplication is 64 x 64.

**[To see a breakdown of runtimes by algorithm and by matrix size, run the `Benchmark.kt` file]**

In all the sizes of matrices I tested, the hybrid method (for at least one threshold value) yielded faster results than both Standard Matrix Multiplication and Strassen's Algorithm.

Overall, the best threshold for matrix size to switch between Standard Matrix Multiplication and Strassen's Algorithm was an n size of 64. All the tested matrix sizes (that were size 64 or larger) performed best with a threshold value of 64 or had the 64 threshold value be a close second to the fastest cutoff value.

Looking just at the runtimes of Standard Matrix Multiplication and Strassen's Algorithm (both of which were consistently much slower than the hybrid method for every matrix size tested), Strassen's was always much slower than traditional multiplication until we got to a matrix size of 2048 x 2048, which was the largest matrix value I was able to test without having my computer run calculations for an extremely long time.