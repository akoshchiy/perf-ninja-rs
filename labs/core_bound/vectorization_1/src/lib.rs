use std::cmp::max;

#[cfg(test)]
mod tests;

pub const SEQUENCE_SIZE: usize = 200; // The length of the generated sequences.
pub const SEQUENCE_COUNT: usize = 16; // The number of sequences to generate for both sequence collections.

pub type Sequence = [u8; SEQUENCE_SIZE];
pub type AlignResult = [i16; SEQUENCE_COUNT];

// The alignment algorithm which computes the alignment of the given sequence
// pairs.
pub fn compute_alignment(sequences1: &[Sequence], sequences2: &[Sequence]) -> AlignResult {
    type Score = i16;
    type SymbolLanes = [u8; SEQUENCE_COUNT];
    type Lanes = [Score; SEQUENCE_COUNT];
    type Column = [Lanes; SEQUENCE_SIZE + 1];

    /*
     * The original loop nest computed one sequence pair at a time. This version
     * computes all pairs in lockstep, so the innermost loop is over independent
     * sequence lanes and is a simple target for LLVM's autovectorizer.
     */
    let sequence_count = sequences1.len();
    debug_assert!(sequence_count <= SEQUENCE_COUNT);
    debug_assert!(sequences2.len() >= sequence_count);

    /*
     * Store symbols position-major: sequence1_by_row[row][lane]. This makes the
     * hot loop read 16 adjacent bytes instead of one byte from each 200-byte
     * sequence.
     */
    let mut sequence1_by_row: [SymbolLanes; SEQUENCE_SIZE] = [[0; SEQUENCE_COUNT]; SEQUENCE_SIZE];
    let mut sequence2_by_col: [SymbolLanes; SEQUENCE_SIZE] = [[0; SEQUENCE_COUNT]; SEQUENCE_SIZE];
    for sequence_idx in 0..sequence_count {
        let sequence1 = &sequences1[sequence_idx];
        let sequence2 = &sequences2[sequence_idx];
        for pos in 0..SEQUENCE_SIZE {
            sequence1_by_row[pos][sequence_idx] = sequence1[pos];
            sequence2_by_col[pos][sequence_idx] = sequence2[pos];
        }
    }

    /*
     * Initialise score values.
     */
    let gap_open: Score = -11;
    let gap_extension: Score = -1;
    let match_score: Score = 6; // previously 'match'
    let mismatch: Score = -4;

    /*
     * Setup the matrix.
     * Note we can compute the entire matrix with just one column in memory,
     * since we are only interested in the last value of the last column in the
     * score matrix.
     */
    let mut score_column: Column = [[0; SEQUENCE_COUNT]; SEQUENCE_SIZE + 1];
    let mut horizontal_gap_column: Column = [[0; SEQUENCE_COUNT]; SEQUENCE_SIZE + 1];

    /*
     * Initialise the first column of the matrix.
     */
    horizontal_gap_column[0] = [gap_open; SEQUENCE_COUNT];
    let mut initial_vertical_gap = gap_open;

    for i in 1..score_column.len() {
        score_column[i] = [initial_vertical_gap; SEQUENCE_COUNT];
        horizontal_gap_column[i] = [initial_vertical_gap + gap_open; SEQUENCE_COUNT];
        initial_vertical_gap += gap_extension;
    }

    /*
     * Compute the main recursion to fill the matrix.
     */
    for col in 1..=SEQUENCE_SIZE {
        let mut last_diagonal_score: Lanes = score_column[0]; // Cache last diagonal score to compute this cell.
        score_column[0] = horizontal_gap_column[0];

        let mut last_vertical_gap: Lanes = [0; SEQUENCE_COUNT];
        for sequence_idx in 0..SEQUENCE_COUNT {
            last_vertical_gap[sequence_idx] = horizontal_gap_column[0][sequence_idx] + gap_open;
            horizontal_gap_column[0][sequence_idx] += gap_extension;
        }

        let diag = sequence2_by_col[col - 1];
        for row in 1..=SEQUENCE_SIZE {
            for sequence_idx in 0..SEQUENCE_COUNT {
                // Compute next score from diagonal direction with match/mismatch.
                let mut best_cell_score = last_diagonal_score[sequence_idx]
                    + (if sequence1_by_row[row - 1][sequence_idx] == diag[sequence_idx] {
                        match_score
                    } else {
                        mismatch
                    });
                // Determine best score from diagonal, vertical, or horizontal
                // direction.
                best_cell_score = max(best_cell_score, last_vertical_gap[sequence_idx]);
                best_cell_score = max(best_cell_score, horizontal_gap_column[row][sequence_idx]);
                // Cache next diagonal value and store optimum in score_column.
                last_diagonal_score[sequence_idx] = score_column[row][sequence_idx];
                score_column[row][sequence_idx] = best_cell_score;
                // Compute the next values for vertical and horizontal gap.
                best_cell_score += gap_open;
                last_vertical_gap[sequence_idx] += gap_extension;
                horizontal_gap_column[row][sequence_idx] += gap_extension;
                // Store optimum between gap open and gap extension.
                last_vertical_gap[sequence_idx] =
                    max(last_vertical_gap[sequence_idx], best_cell_score);
                horizontal_gap_column[row][sequence_idx] =
                    max(horizontal_gap_column[row][sequence_idx], best_cell_score);
            }
        }
    }

    let mut result: AlignResult = [0; SEQUENCE_COUNT];
    if sequence_count == SEQUENCE_COUNT {
        result = score_column[SEQUENCE_SIZE];
    } else {
        result[..sequence_count].copy_from_slice(&score_column[SEQUENCE_SIZE][..sequence_count]);
    }

    result
}

// C++ version includes a branchless max which is ported here (copied from crate lokacore) but
// not used as it doesn't seem to affect branch-misses, and is slower.
//
// Clang-12 compiler generates branches for std::max, which are often mispredicted
// in this benchmark. That's the reason we provide branchless version of max function.
//fn max(a: i16, b: i16) -> i16 {
//    a ^ ((a ^ b) & ((a < b) as i16).wrapping_neg())
//}

// Initialises a pair of sequence collections given a fixed sequence size.
pub fn init() -> (Vec<Sequence>, Vec<Sequence>) {
    use rand::distributions::Uniform;
    use rand::prelude::*;
    let mut random_engine = thread_rng();

    // Simulate DNA alphabet with 4 symbols.
    let symbol_distribution = Uniform::from(0..4);

    let mut generate_sequences = || -> Vec<Sequence> {
        let mut sequences: Vec<Sequence> = vec![[0u8; SEQUENCE_SIZE]; SEQUENCE_COUNT];
        for sequence in &mut sequences {
            sequence.fill_with(|| symbol_distribution.sample(&mut random_engine));
        }
        sequences
    };

    (generate_sequences(), generate_sequences())
}
