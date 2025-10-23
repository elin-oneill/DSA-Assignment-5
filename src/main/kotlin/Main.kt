package org.example

/**
 * Represents a square matrix of size `n × n`.
 *
 * Provides basic matrix operations and supports both
 * traditional and Strassen's divide-and-conquer matrix
 * multiplication.
 *
 * @param n The dimension (number of rows and columns) of the square matrix.
 */
class Matrix(private val n: Int) {
    //The underlying 2D array of matrix elements
    private val data: Array<DoubleArray> = Array(n) { DoubleArray(n) }

    /**
     * Returns the size (dimension) of this square matrix.
     *
     * @return The dimension `n` of the matrix.
     */
    fun size(): Int = n

    /**
     * Returns the element at position ([row], [col]).
     *
     * @param row The row index.
     * @param col The column index.
     * @return The value stored at that position.
     */
    fun get(row: Int, col: Int): Double = data[row][col]

    /**
     * Sets the element at position ([row], [col]) to [value].
     *
     * @param row The row index.
     * @param col The column index.
     * @param value The new value to set.
     */
    fun set(row: Int, col: Int, value: Double) {
        data[row][col] = value
    }

    /**
     * Adds this matrix to [other].
     *
     * @param other The matrix to add.
     * @return A new matrix equal to this + other, or `null` if the dimensions differ.
     */
    fun add(other: Matrix): Matrix? {
        if (n != other.n) return null // Ensure both matrices are the same size (n x n)

        val result = Matrix(n)
        for (i in 0 until n) {
            for (j in 0 until n) {
                result.set(i, j, get(i, j) + other.get(i, j))
            }
        }
        return result
    }

    /**
     * Subtracts [other] from this matrix.
     *
     * @param other The matrix to subtract.
     * @return A new matrix equal to this - other, or `null` if the dimensions differ.
     */
    fun subtract(other: Matrix): Matrix? {
        if (n != other.n) return null // Ensure both matrices are the same size (n x n)

        val result = Matrix(n)
        for (i in 0 until n) {
            for (j in 0 until n) {
                result.set(i, j, get(i, j) - other.get(i, j))
            }
        }
        return result
    }

    /**
     * Multiplies this matrix by [other] using standard
     * matrix multiplication.
     *
     * Time Complexity: O(n^3)
     *
     * @param other The matrix to multiply by.
     * @return The result of this × other, or `null` if dimensions differ.
     */
    fun multiply(other: Matrix): Matrix? {
        if (n != other.n) return null // Ensure both matrices are the same size (n x n)

        val result = Matrix(n) // New matrix to hold the result of the multiplication
        for (i in 0 until n) { // Iterate over each row 'i' of the first matrix
            for (j in 0 until n) { // Iterate over each column 'j' of the second matrix
                var sum = 0.0 // Initialize running sum for the dot product of row i and column j

                // Compute the dot product: sum of (A[i,k] * B[k,j]) for all k
                for (k in 0 until n) {
                    sum += get(i, k) * other.get(k, j)
                }

                result.set(i, j, sum) // Store the computed value in result matrix at position (i, j)
            }
        }
        return result
    }

    /**
     * Multiplies this matrix by [other] using Strassen’s algorithm.
     *
     * If the matrix size is not a power of two, both matrices are
     * padded with zeros to the next power of two before multiplication.
     * The resulting matrix is then cropped back to the original size.
     *
     * @param other The matrix to multiply by.
     * @return The result of this × other, or `null` if dimensions differ.
     */
    fun strassenMultiply(other: Matrix): Matrix? {
        if (n != other.n) return null // Ensure both matrices are the same size (n x n)

        // Pad if n is not a power of 2
        val originalSize = n
        val paddedSize = nextPowerOfTwo(originalSize)
        val A = if (paddedSize == n) this else padToSize(paddedSize)
        val B = if (paddedSize == n) other else other.padToSize(paddedSize)

        val product = strassenRecursive(A, B) ?: return null // Perform the recursive Strassen multiplication

        // If we padded earlier, crop the result back to the original size
        return if (paddedSize == originalSize) product else product.crop(originalSize)
    }

    /**
     * Internal recursive Strassen multiplication helper.
     *
     * Assumes both matrices are square and have dimensions
     * that are powers of two.
     *
     * Time Complexity: O(n^log₂7)
     *
     * @param A The first input matrix.
     * @param B The second input matrix.
     * @return The product matrix A × B.
     */
    private fun strassenRecursive(A: Matrix, B: Matrix): Matrix? {
        // Make sure A and B are the same size
        val n = A.size()
        if (n != B.size()) return null

        // If the matrix is small enough, multiply traditionally
        if (n <= 2) return A.multiply(B)

        // Divide each matrix into four submatrices (quadrants)
        // A becomes [A11 A12; A21 A22], B becomes [B11 B12; B21 B22]
        val half = n / 2
        val (A11, A12, A21, A22) = A.divide()
        val (B11, B12, B21, B22) = B.divide()

        // '!!' means it's not null
        // The seven multiplications necessary for Strassen's Algorithm
        val M1 = strassenRecursive(A11.add(A22)!!, B11.add(B22)!!)!!
        val M2 = strassenRecursive(A21.add(A22)!!, B11)!!
        val M3 = strassenRecursive(A11, B12.subtract(B22)!!)!!
        val M4 = strassenRecursive(A22, B21.subtract(B11)!!)!!
        val M5 = strassenRecursive(A11.add(A12)!!, B22)!!
        val M6 = strassenRecursive(A21.subtract(A11)!!, B11.add(B12)!!)!!
        val M7 = strassenRecursive(A12.subtract(A22)!!, B21.add(B22)!!)!!

        // Combine those to get the resulting matrix!
        val C11 = M1.add(M4)!!.subtract(M5)!!.add(M7)!!
        val C12 = M3.add(M5)!!
        val C21 = M2.add(M4)!!
        val C22 = M1.subtract(M2)!!.add(M3)!!.add(M6)!!

        val result = Matrix(n)
        for (i in 0 until half) {
            for (j in 0 until half) {
                result.set(i, j, C11.get(i, j))
                result.set(i, j + half, C12.get(i, j))
                result.set(i + half, j, C21.get(i, j))
                result.set(i + half, j + half, C22.get(i, j))
            }
        }
        return result
    }

    /**
     * Multiply this matrix by [other] using Strassen's algorithm but
     * switch to standard multiplication when subproblem size <= [threshold].
     *
     * This performs the hybrid recursively and is useful to benchmark
     * hybrid strategies (threshold measured in matrix dimension).
     *
     * @param other The matrix to multiply by.
     * @param threshold When a recursive subproblem has size <= threshold,
     *                  the method uses the standard matrix multiplication.
     * @return this × other, or null if dimensions mismatch.
     */
    fun strassenMultiplyHybrid(other: Matrix, threshold: Int): Matrix? {
        if (this.n != other.n) return null // Check if both matrices are the same size
        val originalSize = n
        val paddedSize = nextPowerOfTwo(originalSize) // Pad up to the next power of 2 if needed

        val A = if (paddedSize == n) this else padToSize(paddedSize)
        val B = if (paddedSize == n) other else other.padToSize(paddedSize)

        // Perform the hybrid Strassen multiplication
        val C_padded = strassenRecursiveHybrid(A, B, threshold) ?: return null

        // If padded, crop the final result back to the original size before returning
        return if (paddedSize == originalSize) C_padded else C_padded.crop(originalSize)
    }

    /**
     * Internal recursive helper function used by [strassenMultiplyHybrid].
     *
     * This function performs a recursive matrix multiplication using a hybrid
     * Strassen algorithm. It assumes that both [A] and [B] are square matrices
     * of the same size, and that their dimensions are powers of two. The method
     * applies Strassen's divide-and-conquer approach for matrices larger than
     * [threshold], and switches to conventional matrix multiplication when the
     * submatrix size becomes smaller than or equal to [threshold].
     *
     * @param A The left matrix. Must be square and the same size as [B].
     * @param B The right matrix. Must be square and the same size as [A].
     * @param threshold The smallest matrix dimension at which Strassen’s algorithm is applied.
     * When the size of the submatrix is ≤ [threshold], standard multiplication is used.
     * @return A new [Matrix] representing the product of [A] and [B], or `null` if the input
     * matrices are incompatible in size.
     */
    private fun strassenRecursiveHybrid(A: Matrix, B: Matrix, threshold: Int): Matrix? {
        val n = A.size()
        if (n != B.size()) return null // A and B must have same dimensions and be square
        if (n <= threshold) return A.multiply(B) // Switch to conventional multiplication

        // Same structure as strassenRecursive but using the hybrid recursion
        // Split both matrices into 4 submatrices each (quadrants):
        val half = n / 2
        val (A11, A12, A21, A22) = A.divide()
        val (B11, B12, B21, B22) = B.divide()

        // The seven Strassen multiplications
        val M1 = strassenRecursiveHybrid(A11.add(A22)!!, B11.add(B22)!!, threshold)!!
        val M2 = strassenRecursiveHybrid(A21.add(A22)!!, B11, threshold)!!
        val M3 = strassenRecursiveHybrid(A11, B12.subtract(B22)!!, threshold)!!
        val M4 = strassenRecursiveHybrid(A22, B21.subtract(B11)!!, threshold)!!
        val M5 = strassenRecursiveHybrid(A11.add(A12)!!, B22, threshold)!!
        val M6 = strassenRecursiveHybrid(A21.subtract(A11)!!, B11.add(B12)!!, threshold)!!
        val M7 = strassenRecursiveHybrid(A12.subtract(A22)!!, B21.add(B22)!!, threshold)!!

        // Compute final 4 quadrants of the resulting matrix
        val C11 = M1.add(M4)!!.subtract(M5)!!.add(M7)!!
        val C12 = M3.add(M5)!!
        val C21 = M2.add(M4)!!
        val C22 = M1.subtract(M2)!!.add(M3)!!.add(M6)!!

        // Combine the 4 computed quadrants into a single full matrix
        val result = Matrix(n)
        for (i in 0 until half) {
            for (j in 0 until half) {
                result.set(i, j, C11.get(i, j))
                result.set(i, j + half, C12.get(i, j))
                result.set(i + half, j, C21.get(i, j))
                result.set(i + half, j + half, C22.get(i, j))
            }
        }
        return result // Returns merged product matrix
    }

    /**
     * Divides this matrix into four quadrants of size (n/2) × (n/2).
     *
     * @return A list containing the submatrices [A11, A12, A21, A22].
     */
    fun divide(): List<Matrix> {
        val half = n / 2
        val A11 = Matrix(half)
        val A12 = Matrix(half)
        val A21 = Matrix(half)
        val A22 = Matrix(half)

        // Copy elements from the original matrix into each submatrix
        for (i in 0 until half) {
            for (j in 0 until half) {
                A11.set(i, j, get(i, j))
                A12.set(i, j, get(i, j + half))
                A21.set(i, j, get(i + half, j))
                A22.set(i, j, get(i + half, j + half))
            }
        }
        // Return all four quadrants as a list
        return listOf(A11, A12, A21, A22)
    }

    /**
     * Pads this matrix with zeros to create a new square matrix
     * of size [newSize] × [newSize].
     *
     * @param newSize The desired new dimension.
     * @return A new matrix containing the original data and padded zeros.
     */
    fun padToSize(newSize: Int): Matrix {
        val result = Matrix(newSize)

        // Copy existing matrix values into the top left corner of new matrix
        for (i in 0 until n) {
            for (j in 0 until n) {
                result.set(i, j, get(i, j))
            }
        }
        return result
    }

    /**
     * Crops this matrix back to the given [size].
     *
     * @param size The new (smaller) dimension.
     * @return A cropped version of the matrix.
     */
    fun crop(size: Int): Matrix {
        val result = Matrix(size)

        // Copy only the top left 'size x size' portion of the matrix
        for (i in 0 until size) {
            for (j in 0 until size) {
                result.set(i, j, get(i, j))
            }
        }
        return result
    }

    /**
     * Computes the smallest power of two greater than or equal to [x].
     *
     * @param x The input number.
     * @return The smallest power of two ≥ x.
     */
    fun nextPowerOfTwo(x: Int): Int {
        var p = 1
        while (p < x) p *= 2
        return p
    }
}
