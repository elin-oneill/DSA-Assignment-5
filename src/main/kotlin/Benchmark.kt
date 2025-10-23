package org.example

import kotlin.random.Random
import kotlin.system.measureNanoTime

/**
 * Utility function that generates a random square matrix of size [n].
 *
 * @param n Size of the matrix (rows and columns).
 * @param seed Random seed for reproducibility.
 * @return A random [Matrix] with entries in the range [-1, 1].
 */
fun randomMatrix(n: Int, seed: Int): Matrix {
    val r = Random(seed)
    val m = Matrix(n)
    for (i in 0 until n)
        for (j in 0 until n)
            m.set(i, j, r.nextDouble(-1.0, 1.0))
    return m
}

/**
 * Measures average runtime of a function that performs matrix multiplication.
 *
 * @param action Function returning a [Matrix] to time.
 * @param reps Number of repetitions for averaging (default = 3).
 * @param discardFirst Whether to discard the first measurement (helps account for warmup time).
 * @return Average runtime in milliseconds.
 */
fun timeFnMillis(action: () -> Matrix?, reps: Int = 3, discardFirst: Boolean = false): Double {
    val times = mutableListOf<Long>()

    // Repeat the action multiple times to get a reliable average
    for (i in 1..reps) {
        val t = measureNanoTime {
            // Execute the matrix operation; ensure it doesn't return null
            val result = action() ?: throw RuntimeException("Multiplication returned null.")
        }
        times.add(t)
    }

    // Optionally remove the first measurement (helps ignore warmup time)
    if (discardFirst && times.size > 1) times.removeAt(0)

    // Convert nanoseconds to milliseconds and return the average time
    return times.map { it / 1_000_000.0 }.average()
}

/**
 * Benchmark runner that compares:
 *  - Standard matrix multiplication
 *  - Strassen’s algorithm
 *  - Hybrid Strassen algorithm (with varying thresholds)
 *
 * The program reports runtime (in ms) for each algorithm on increasing matrix sizes,
 * and identifies the best performing hybrid threshold for each size.
 *
 * Adjust `sizes`, `thresholdsToTry`, and `reps` as needed for your environment.
 */
fun main() {
    val sizes = listOf(16, 32, 64, 128, 256, 512, 1024, 2048) // Matrix sizes to test
    val reps = 3 // Number of repetitions for each timing measurement
    val seedBase = 42 // Random seed base to ensure reproducibility of random matrices
    val thresholdsToTry = listOf(4, 8, 16, 32, 64, 128, 256, 512, 1024) // Thresholds where hybrid switches from Strassen to standard

    println("\nBenchmarking standard, Strassen, and hybrid multiplication:\n")

    // Loop over each matrix size
    for (n in sizes) {
        // Generate two random n×n matrices with deterministic seeds
        val A = randomMatrix(n, seedBase + n)
        val B = randomMatrix(n, seedBase + n + 1)
        println("Matrix size: $n × $n")

        // Standard Multiplication benchmark
        val tMultiply = timeFnMillis({ A.multiply(B) }, reps = reps, discardFirst = true)
        println("Standard multiply: ${"%.3f".format(tMultiply)} ms")

        // Strassen Multiplication benchmark
        val tStrassen = timeFnMillis({ A.strassenMultiply(B) }, reps = reps, discardFirst = true)
        println("Strassen multiply: ${"%.3f".format(tStrassen)} ms")

        // Hybrid benchmark for multiple thresholds
        val thresholdResults = mutableListOf<Pair<Int, Double>>()
        for (th in thresholdsToTry) {
            // Measure runtime for hybrid Strassen with a given threshold
            val tHybrid = timeFnMillis({ A.strassenMultiplyHybrid(B, th) }, reps = reps, discardFirst = true)
            thresholdResults.add(th to tHybrid)
            println("Hybrid (threshold=$th): ${"%.3f".format(tHybrid)} ms")
        }
        // Find the threshold that gives the lowest average runtime
        val best = thresholdResults.minByOrNull { it.second }!!
        println("Best hybrid threshold: ${best.first} (mean ${"%.3f".format(best.second)} ms)\n")
    }
}
