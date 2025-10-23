package org.example

import org.junit.jupiter.api.Assertions.*
import org.junit.jupiter.api.Test
import kotlin.random.Random

/**
 * Unit tests for the [Matrix] class.
 *
 * These tests verify correctness of:
 * - Standard matrix multiplication [Matrix.multiply]
 * - Strassen’s algorithm [Matrix.strassenMultiply]
 * - Hybrid Strassen approach [Matrix.strassenMultiplyHybrid]
 * - Padding and cropping utility functions
 *
 * The tests use both fixed and random matrices to ensure equivalence
 * between algorithms under a variety of conditions.
 */
class MatrixTest {
    /**
     * Helper function that checks approximate equality between two matrices.
     *
     * @param a First matrix to compare.
     * @param b Second matrix to compare.
     * @param eps Tolerance for floating-point equality (default = 1e-8).
     */
    private fun approxEqual(a: Matrix, b: Matrix, eps: Double = 1e-8) {
        assertEquals(a.size(), b.size(), "Matrix sizes differ")
        val n = a.size()
        for (i in 0 until n) {
            for (j in 0 until n) {
                assertEquals(a.get(i, j), b.get(i, j), eps, "Entry ($i,$j) differs")
            }
        }
    }

    /**
     * Generates a random square matrix of size [n].
     *
     * @param n Size of the matrix (number of rows/columns).
     * @param seed Random seed for reproducibility.
     * @return Randomly initialized matrix with values in [-5, 5].
     */
    private fun randomMatrix(n: Int, seed: Int = 0): Matrix {
        val r = Random(seed)
        val m = Matrix(n)
        for (i in 0 until n)
            for (j in 0 until n)
                m.set(i, j, r.nextDouble(-5.0, 5.0))
        return m
    }

    /**
     * Verifies correctness of [Matrix.multiply] and [Matrix.strassenMultiply]
     * for a simple fixed 2×2 example.
     */
    @Test
    fun `should return correct multiplied matrix for 2x2 example`() {
        val A = Matrix(2)
        A.set(0, 0, 1.0); A.set(0, 1, 2.0)
        A.set(1, 0, 3.0); A.set(1, 1, 4.0)

        val B = Matrix(2)
        B.set(0, 0, 5.0); B.set(0, 1, 6.0)
        B.set(1, 0, 7.0); B.set(1, 1, 8.0)

        val expected = Matrix(2)
        expected.set(0,0, 1.0*5 + 2.0*7)
        expected.set(0,1, 1.0*6 + 2.0*8)
        expected.set(1,0, 3.0*5 + 4.0*7)
        expected.set(1,1, 3.0*6 + 4.0*8)

        val standard = A.multiply(B)!!
        val strassen = A.strassenMultiply(B)!!

        approxEqual(expected, standard)
        approxEqual(expected, strassen)
        approxEqual(standard, strassen)
    }

    /**
     * Compares standard multiplication and Strassen’s algorithm
     * on random matrices of various sizes.
     */
    @Test
    fun `compare if strassen and standard multiplication return equal matrices`() {
        for (n in listOf(1, 2, 3, 4, 5, 8)) {
            val A = randomMatrix(n, seed = n * 13)
            val B = randomMatrix(n, seed = n * 31)
            val standard = A.multiply(B)!!
            val strassen = A.strassenMultiply(B)!!
            approxEqual(standard, strassen, eps = 1e-6)
        }
    }

    /**
     * Verifies that hybrid Strassen multiplication produces results
     * identical to standard multiplication and Strassen’s algorithm.
     */
    @Test
    fun `verify hybrid equals standard and strassen result`() {
        val sizes = listOf(2, 4, 8, 16)
        val thresholds = listOf(1, 2, 4, 8)
        for (n in sizes) {
            val A = randomMatrix(n, seed = n + 7)
            val B = randomMatrix(n, seed = n + 13)
            val expected = A.multiply(B)!!
            val strassen = A.strassenMultiply(B)!!
            approxEqual(expected, strassen)
            for (t in thresholds) {
                val hybrid = A.strassenMultiplyHybrid(B, t)!!
                approxEqual(expected, hybrid)
            }
        }
    }

    /**
     * Confirms that matrix padding and cropping preserve data integrity.
     */
    @Test
    fun `checks padding preserves data integrity`() {
        val A = Matrix(3)
        var v = 1.0
        for (i in 0 until 3) for (j in 0 until 3) A.set(i, j, v++)
        val padded = A.padToSize(4)
        assertEquals(4, padded.size())
        for (i in 0 until 3) for (j in 0 until 3)
            assertEquals(A.get(i, j), padded.get(i, j))
        for (i in 3 until 4) for (j in 0 until 4)
            assertEquals(0.0, padded.get(i, j))
        for (i in 0 until 4) for (j in 3 until 4)
            assertEquals(0.0, padded.get(i, j))
        val cropped = padded.crop(3)
        for (i in 0 until 3) for (j in 0 until 3)
            assertEquals(A.get(i,j), cropped.get(i,j))
    }
}
