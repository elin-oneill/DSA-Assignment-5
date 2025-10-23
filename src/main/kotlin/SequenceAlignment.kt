package org.example

/**
 * Represents possible directions for backtracking in dynamic programming matrix.
 */
enum class Direction {
    NONE,
    DIAG,
    UP,
    LEFT
}

/**
 * Holds the result of a sequence alignment.
 *
 * @property alignedSeq1 The aligned version of the first sequence.
 * @property alignedSeq2 The aligned version of the second sequence.
 * @property score The optimal alignment score.
 */
data class AlignmentResult(
    val alignedSeq1: String,
    val alignedSeq2: String,
    val score: Int
)

/**
 * A dynamic programming implementation of the Smith–Waterman algorithm
 * for local sequence alignment between two protein sequences.
 *
 * This algorithm finds the best matching region between two sequences
 * rather than forcing a global alignment.
 *
 * @param match The score awarded for a character match.
 * @param mismatch The penalty for a character mismatch.
 * @param gap The penalty for introducing a gap ('-') in the alignment.
 */
class SequenceAligner(
    private val match: Int = 2,
    private val mismatch: Int = -1,
    private val gap: Int = -2
) {
    /**
     * Performs the Smith–Waterman local alignment on two input sequences.
     *
     * @param s1 The first input sequence.
     * @param s2 The second input sequence.
     * @return An [AlignmentResult] containing the aligned subsequences and their score.
     */
    fun smithWaterman(s1: String, s2: String): AlignmentResult {
        val n = s1.length
        val m = s2.length

        // Dynamic Programming table storing alignment scores
        // Sizes are index +1 to account for 1st row and column being all zeros
        val score = Array(n + 1) { IntArray(m + 1) }

        // Table storing movement directions for backtracking
        val pointer = Array(n + 1) { Array(m + 1) { Direction.NONE } }

        var maxScore = 0 // Initialize max score to zero
        // Store the coords of the cell with the highest score found so far
        var maxI = 0
        var maxJ = 0

        // Fill dynamic programming matrix
        // Smith–Waterman has 0 as a lower bound
        for (i in 1..n) { // Iterate through sequence 1
            for (j in 1..m) { // Iterate through sequence 2
                val char1 = s1[i - 1] // -1 because there's an extra row and column at index 0 we need to skip
                val char2 = s2[j - 1]

                // Calculate possible scores from diagonal (match/mismatch),
                // up (gap in s2), and left (gap in s1)
                val diag = score[i - 1][j - 1] + if (char1 == char2) match else mismatch
                val up = score[i - 1][j] + gap
                val left = score[i][j - 1] + gap

                // Take maximum of possible directions or reset to 0 (local)
                val cellScore = maxOf(0, diag, up, left)
                score[i][j] = cellScore

                // Record backtracking direction based on which move gave the max score
                pointer[i][j] = when (cellScore) {
                    0 -> Direction.NONE
                    diag -> Direction.DIAG
                    up -> Direction.UP
                    left -> Direction.LEFT
                    else -> Direction.NONE
                }

                // Track position of highest scoring cell
                if (cellScore > maxScore) {
                    maxScore = cellScore
                    maxI = i
                    maxJ = j
                }
            }
        }

        // If no positive score found, return empty alignment
        if (maxScore <= 0) {
            return AlignmentResult("", "", 0)
        }

        // Backtrack from highest scoring cell to reconstruct alignment
        val aligned1 = StringBuilder() // Creates empty mutable string
        val aligned2 = StringBuilder() // Creates empty mutable string
        var i = maxI
        var j = maxJ

        // Continue backtracking until reaching either a 0 score or NONE direction
        while (i > 0 && j > 0 && pointer[i][j] != Direction.NONE && score[i][j] > 0) {
            when (pointer[i][j]) {
                Direction.DIAG -> {
                    aligned1.append(s1[i - 1]) // Add char from sequence 1
                    aligned2.append(s2[j - 1]) // Add char from sequence 2
                    i--; j-- // Move diagonally
                }
                Direction.UP -> {
                    aligned1.append(s1[i - 1]) // Add char from sequence 1
                    aligned2.append('-') // Add a gap in sequence 2
                    i-- // Move up
                }
                Direction.LEFT -> {
                    aligned1.append('-') // Add a gap in sequence 1
                    aligned2.append(s2[j - 1]) // Add char from sequence 2
                    j-- // Move left
                }
                else -> break
            }
        }

        // Reverse the alignments since we built them backwards
        return AlignmentResult(
            alignedSeq1 = aligned1.reverse().toString(),
            alignedSeq2 = aligned2.reverse().toString(),
            score = maxScore
        )
    }

    /**
     * Prints a visual alignment between two sequences.
     *
     * Displays both aligned sequences and a middle line showing:
     * - '|' (line) for matches
     * - '.' (period) for mismatches
     * - ' ' (space) for gaps
     *
     * @param aln The [AlignmentResult] to print.
     */
    fun prettyPrint(aln: AlignmentResult) {
        // Extract aligned sequences from the result
        val a = aln.alignedSeq1
        val b = aln.alignedSeq2

        val n = maxOf(a.length, b.length) // Determine the length to iterate over
        val sbMatch = StringBuilder() // Build the "match line" (|, ., or space) as empty mutable string

        // Iterate through each aligned position
        for (k in 0 until n) {
            // Get current characters from each sequence, or '-' if one sequence is shorter
            val ca = if (k < a.length) a[k] else '-'
            val cb = if (k < b.length) b[k] else '-'

            // Decide which symbol to display between sequences
            val mark = when {
                ca == '-' || cb == '-' -> ' ' // Gap
                ca == cb -> '|' // Match
                else -> '.' // Mismatch
            }
            sbMatch.append(mark) // Add comparison symbol to match line
        }

        // Print the 3 lines
        println("Alignment Score: ${aln.score}")
        println(a)
        println(sbMatch.toString())
        println(b)
    }
}

fun main() {
    val genomeSnippet = "TGGCGACAACCGTAGCGGAATATTTTCGCGACCAGGGAAAACGGGTCGTGCTTTTTATCGATTCCATGACCCGTTATGCGCGTGCTTTGCGAGACGTGGCACTGGCGTCGGGAGAGCGTCCGGCTCGTCGAGGTTATCCCGCCTCCGTATTCGATAATTTGCCCCGCTTGCTGGAACGCCCAGGGGCGACCAGCGAGGGAAGCATTACTGCCTTTTATACGGTACTGCTGGAAAGCGAGGAAGAGGCGGACCCGATGGCGGATGAAATTCGCTCTATCCTTGACGGTCACCTGTATCTGAGCAGAAAGCTGGCCGGGCAGGGACATTACCCGGCAATCGATGTACTGAAAAGCGTAAGCCGCGTTTTT"
    val testAgainst = "TGGCCACCACGATAGCAGAATTTTTTCGCGATAATGGAAAGCGAGTCGTCTTGCTTGCCGACTCACTGACGCGTTATGCCAGGGCCGCACGGGAAATCGCTCTGGCCGCCGGAGAGACCGCGGTTTCTGGAGAATATCCGCCAGGCGTATTTAGTGCATTGCCACGACTTTTAGAACGTACGGGAATGGGAGAAAAAGGCAGTATTACCGCATTTTATACGGTACTGGTGGAAGGCGATGATATGAATGAGCCGTTGGCGGATGAAGTCCGTTCACTGCTTGATGGACATATTGTACTATCCCGACGGCTTGCAGAGAGGGGGCATTATCCTGCCATTGACGTGTTGGCAACGCTCAGCCGCGTTTTT"

    val aligner = SequenceAligner(match = 2, mismatch = -1, gap = -2)
    val result = aligner.smithWaterman(genomeSnippet, testAgainst)

    println("Smith–Waterman Local Alignment Result:")
    aligner.prettyPrint(result)

    /**
     * Result of running code above:
     *
     * Smith–Waterman Local Alignment Result:
     * Alignment Score: 367
     * TGGCGACAACCGTAGCGGAATATTTTCGCGACCAGGGAAAACGGGTCGTGCTT-TTTATCGATTCCATGACCCGTTATGCGCGTGCTTTGCGAGACGTGGCACTGG-CGTCGG-GAGAGCGTCCGGCTCGTCGAGGTTATCCCGCC-TCCGTATTCGATAATTTGCCCCG-CTTGCTGGAACGCCCAGG--GGCGACCAGCGAGGGAAGCATTACTGCCTTTTATACGGTACTGCTGGAAAGCGAGGAAGAGGCGGACCCGATGGCGGATGAAATTCGCTCTATCCTTGACGGTCA-CCTGTATCTGAGCAGAAAGCTGGCCGGGCAGGGACATTACCCGGCAATCGATGTACT-GAAAAGCGTAAGCCGCGTTTTT
     * ||||.||.||..||||.||||.|||||||||..|.|||||.||.||||| ||| .||..|||.||..||||.||||||||..|.||....||.||..|.||.|||| ||.||| ||||.||  |||.|..|.|||..||| ||||| ..||||||...|...|||||.|| ||| .|.|||||..|.||  .|.|| .| ..|.||.||.|||||.||.|||||||||||||||.|||||.||||.||...|...||.|||.|||||||||||.|.||.||..|.|||||.||.|| ..|||| ||...|.||..|||.||.|.|..|||.|||||.||.||.||.||.||..| |.||.|| |.||||||||||||
     * TGGCCACCACGATAGCAGAATTTTTTCGCGATAATGGAAAGCGAGTCGT-CTTGCTTGCCGACTCACTGACGCGTTATGCCAGGGCCGCACGGGAAATCGCTCTGGCCGCCGGAGAGACCG--CGGTTTCTGGAGAATAT-CCGCCAGGCGTATTTAGTGCATTGCCACGACTT-TTAGAACGTACGGGAATGGGA-GA-AAAAGGCAGTATTACCGCATTTTATACGGTACTGGTGGAAGGCGATGATATGAATGAGCCGTTGGCGGATGAAGTCCGTTCACTGCTTGATGGACATATTGTA-CTATCCCGACGGCTTGCAGAGAGGGGGCATTATCCTGCCATTGACGTGTTGGCAACGC-TCAGCCGCGTTTTT
     *
     */
}
