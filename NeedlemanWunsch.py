import numpy as np

def needleman_wunsch(seq1, seq2, match_score, mismatch_score, gap_score):
    n = len(seq1)
    m = len(seq2)

    scoring = np.zeros((n + 1, m + 1))
    traceback = np.zeros((n + 1, m + 1), dtype=str)

    for i in range(1, n + 1):
        scoring[i, 0] = scoring[i - 1, 0] + gap_score
        traceback[i, 0] = "V"
    for j in range(1, m + 1):
        scoring[0, j] = scoring[0, j - 1] + gap_score
        traceback[0, j] = "H"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            match = scoring[i-1, j-1] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
            delete = scoring[i - 1, j] + gap_score
            insert = scoring[i, j - 1] + gap_score

            scoring[i, j] = max(match, delete, insert)

            if scoring[i, j] == match:
                traceback[i, j] = "D"
            elif scoring[i, j] == delete:
                traceback[i, j] = "V"
            else:
                traceback[i, j] = "H"

    aligned_seq1 = ""
    aligned_seq2 = ""
    i, j = n, m

    while i > 0 or j > 0:
        if i > 0 and j > 0 and traceback[i, j] == "D":
            aligned_seq1 = seq1[i - 1] + aligned_seq1
            aligned_seq2 = seq2[j - 1] + aligned_seq2
            i -= 1
            j -= 1
        elif i > 0 and (traceback[i, j] == "V" or j == 0):
            aligned_seq1 = seq1[i - 1] + aligned_seq1
            aligned_seq2 = "-" + aligned_seq2
            i -= 1
        else:  # traceback[i, j] == "H"
            aligned_seq1 = "-" + aligned_seq1
            aligned_seq2 = seq2[j - 1] + aligned_seq2
            j -= 1

    print("\nMATRIZ DE PUNTUACIONES (SCORING):")
    header = "     " + "  ".join(["-"] + list(seq2))
    print(header)
    for i in range(n + 1):
        fila = ["-" if i == 0 else seq1[i - 1]]
        fila += [f"{scoring[i, j]:3.0f}" for j in range(m + 1)]
        print("  ".join(f"{x:>3}" for x in fila))

    print("\nMATRIZ DE TRACEBACK:")
    print(header)
    for i in range(n + 1):
        fila = ["-" if i == 0 else seq1[i - 1]]
        fila += [traceback[i, j] if traceback[i, j] != "" else "." for j in range(m + 1)]
        print("  ".join(f"{x:>3}" for x in fila))

    return scoring[n, m], aligned_seq1, aligned_seq2

seq_a = "AGCGTTA"
seq_b = "ACGTGA"
match = 5
mismatch = -4
gap = -6

score, align1, align2 = needleman_wunsch(seq_a, seq_b, match, mismatch, gap)

print(f"Puntaje del alineamiento: {score}")
print(f"Alineamiento 1: {align1}")
print(f"Alineamiento 2: {align2}")