"""Find related DNA motifs using nucleotide profiles."""

from math import isclose, prod

NUCLEOTIDES = "ACGT"


def score(motifs: list[str]) -> int:
    """Return the total number of mismatches from the consensus."""
    columns = list(zip(*motifs))
    consensus = [max(NUCLEOTIDES, key=column.count) for column in columns]
    return sum(
        len(column) - column.count(base)
        for column, base in zip(columns, consensus)
    )


def profile_with_pseudocounts(motifs: list[str]) -> dict[str, list[float]]:
    """Build a profile matrix using pseudocount +1."""
    columns = list(zip(*motifs))
    denominator = len(motifs) + len(NUCLEOTIDES)
    return {
        base: [(column.count(base) + 1) / denominator for column in columns]
        for base in NUCLEOTIDES
    }


def profile_probability(pattern: str, profile: dict[str, list[float]]) -> float:
    """Return Pr(pattern | profile)."""
    return prod(profile[base][index] for index, base in enumerate(pattern))


def profile_most_probable_kmer(
    text: str, k: int, profile: dict[str, list[float]]
) -> str:
    """Return the first profile-most probable k-mer in text."""
    best_kmer = text[:k]
    best_probability = profile_probability(best_kmer, profile)

    for start in range(1, len(text) - k + 1):
        kmer = text[start : start + k]
        probability = profile_probability(kmer, profile)
        # Products of the same factors can round differently in float arithmetic.
        if probability > best_probability and not isclose(
            probability, best_probability, rel_tol=1e-14
        ):
            best_kmer = kmer
            best_probability = probability

    return best_kmer


def greedy_motif_search(dna: list[str], k: int) -> list[str]:
    """Return motifs found by greedy search with pseudocounts."""
    first_sequence, *remaining_sequences = dna
    best_motifs = [sequence[:k] for sequence in dna]
    best_score = score(best_motifs)

    for start in range(len(first_sequence) - k + 1):
        motifs = [first_sequence[start : start + k]]
        for sequence in remaining_sequences:
            profile = profile_with_pseudocounts(motifs)
            motifs.append(profile_most_probable_kmer(sequence, k, profile))

        current_score = score(motifs)
        if current_score < best_score:
            best_motifs = motifs
            best_score = current_score

    return best_motifs
