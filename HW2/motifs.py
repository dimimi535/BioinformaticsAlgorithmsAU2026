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
