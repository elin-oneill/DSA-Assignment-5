package org.example

import org.junit.jupiter.api.Assertions.*
import org.junit.jupiter.api.Test

/**
 * Unit tests for [SequenceAligner], verifying the correctness of the Smith–Waterman
 * local alignment implementation.
 */
class SequenceAlignerTest {
    /**
     * Tests that identical sequences align perfectly with a full match score.
     */
    @Test
    fun `check identical strings have perfect match score`() {
        val aligner = SequenceAligner(match = 2, mismatch = -1, gap = -2)
        val result = aligner.smithWaterman("ACGT", "ACGT")

        assertEquals("ACGT", result.alignedSeq1)
        assertEquals("ACGT", result.alignedSeq2)
        assertEquals(8, result.score) // 4 matches × 2 points each
    }

    /**
     * Tests that completely mismatched sequences produce a zero alignment score
     * (since Smith–Waterman performs local alignment).
     */
    @Test
    fun `check complete mismatched strings have zero score`() {
        val aligner = SequenceAligner(match = 2, mismatch = -1, gap = -2)
        val result = aligner.smithWaterman("AAAA", "TTTT")

        assertEquals(0, result.score)
        assertTrue(result.alignedSeq1.isEmpty())
        assertTrue(result.alignedSeq2.isEmpty())
    }

    /**
     * Tests that local alignment correctly identifies a shared substring.
     *
     */
    @Test
    fun `check partial local alignment`() {
        val aligner = SequenceAligner(match = 2, mismatch = -1, gap = -2)
        val result = aligner.smithWaterman("ACGTAC", "GGACGT")

        assertTrue(result.alignedSeq1.contains("ACGT"))
        assertTrue(result.alignedSeq2.contains("ACGT"))
        assertTrue(result.score > 0)
    }

    /**
     * Tests that gaps are introduced correctly in the alignment when sequences differ by insertions or deletions.
     */
    @Test
    fun `check gap alignment`() {
        val aligner = SequenceAligner()
        val result = aligner.smithWaterman("GATTACA", "GATACA")

        // The best local alignment should introduce a gap
        println("Aligned 1: ${result.alignedSeq1}")
        println("Aligned 2: ${result.alignedSeq2}")
        assertTrue(result.alignedSeq1.contains('-') || result.alignedSeq2.contains('-'))
    }

    /**
     * Tests behavior on empty input sequences (should safely return empty alignment with score 0).
     */
    @Test
    fun `checks empty input has zero score`() {
        val aligner = SequenceAligner()
        val result = aligner.smithWaterman("", "")

        assertEquals("", result.alignedSeq1)
        assertEquals("", result.alignedSeq2)
        assertEquals(0, result.score)
    }
}
