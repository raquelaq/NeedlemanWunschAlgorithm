import numpy as np
import random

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

# seq_a = "AGCGTTA"
# seq_b = "ACGTGA"
# match = 5
# mismatch = -4
# gap = -6
#
# score, align1, align2 = needleman_wunsch(seq_a, seq_b, match, mismatch, gap)
#
# print(f"Puntaje del alineamiento: {score}")
# print(f"Alineamiento 1: {align1}")
# print(f"Alineamiento 2: {align2}")

def greedy_lookahead_alignment(seq1, seq2):
    """
    Alineamiento voraz con 'lookahead' de 1 posición.
    - Mantiene matches cuando es posible.
    - Solo introduce huecos si permiten conseguir un match inmediato.
    - En otro caso, acepta un mismatch.
    """
    i, j = 0, 0
    aligned1 = []
    aligned2 = []

    while i < len(seq1) and j < len(seq2):
        if seq1[i] == seq2[j]:
            # Emparejamiento directo
            aligned1.append(seq1[i])
            aligned2.append(seq2[j])
            i += 1
            j += 1
        else:
            # Miramos 1 posición hacia delante
            next_match_in_seq1 = (i + 1 < len(seq1) and seq1[i+1] == seq2[j])
            next_match_in_seq2 = (j + 1 < len(seq2) and seq1[i] == seq2[j+1])

            if next_match_in_seq1 and not next_match_in_seq2:
                # Metemos hueco en seq2 para alinear mejor seq1[i+1] con seq2[j]
                aligned1.append(seq1[i])
                aligned2.append("-")
                i += 1
            elif next_match_in_seq2 and not next_match_in_seq1:
                # Metemos hueco en seq1 para alinear mejor seq1[i] con seq2[j+1]
                aligned1.append("-")
                aligned2.append(seq2[j])
                j += 1
            elif next_match_in_seq1 and next_match_in_seq2:
                # Si ambos darían match, preferimos abrir solo un hueco,
                # por ejemplo en la secuencia más corta o simplemente en seq2
                aligned1.append(seq1[i])
                aligned2.append("-")
                i += 1
            else:
                # Ninguna mirada adelante arregla nada: aceptamos mismatch
                aligned1.append(seq1[i])
                aligned2.append(seq2[j])
                i += 1
                j += 1

    # Si quedan restos en alguna secuencia, los alineamos con huecos
    while i < len(seq1):
        aligned1.append(seq1[i])
        aligned2.append("-")
        i += 1

    while j < len(seq2):
        aligned1.append("-")
        aligned2.append(seq2[j])
        j += 1

    # Unimos en cadenas
    aligned_seq1 = "".join(aligned1)
    aligned_seq2 = "".join(aligned2)

    return aligned_seq1, aligned_seq2

def compute_score(a1, a2, match=1, mismatch=-1, gap=-2):
    total = 0
    for c1, c2 in zip(a1, a2):
        if c1 == "-" or c2 == "-":
            total += gap
        elif c1 == c2:
            total += match
        else:
            total += mismatch
    return total

def pretty_print_alignment(title, seq1, seq2, score):
    print(f"\n🔹 {title}")
    print("   ───────────────────────────────────────")
    print(f"   Alineamiento 1:   {seq1}")
    print(f"   Alineamiento 2:   {seq2}")
    print(f"   Puntuación total: {score}")
    print("   ───────────────────────────────────────")


def test_algorithms(seq1, seq2):
    print("\n===================================================")
    print(f" PRUEBA DE ALINEAMIENTO")
    print(f" Secuencia 1 : {seq1}")
    print(f" Secuencia 2 : {seq2}")
    print("===================================================\n")

    # Needleman–Wunsch
    nw_score, nw1, nw2 = needleman_wunsch(seq1, seq2, 1, -1, -2)
    pretty_print_alignment("Needleman–Wunsch (óptimo global)", nw1, nw2, nw_score)

    # Algoritmo Greedy
    gr1, gr2 = greedy_lookahead_alignment(seq1, seq2)
    gr_score = compute_score(gr1, gr2)

    pretty_print_alignment("Algoritmo propio (Greedy Lookahead)", gr1, gr2, gr_score)

    print("\nComparación:")
    print("  - Needleman–Wunsch encuentra el alineamiento óptimo global.")
    print("  - El algoritmo Greedy puede fallar si tomar una decisión local empeora el futuro.")
    print("---------------------------------------------------------------\n")



# =========================================
# 5. Ejemplos para entregar
# =========================================

# Ejemplos manuales
test_algorithms("AGCGTTA", "ACGTGA")
test_algorithms("ATCG", "ATGG")
test_algorithms("GATTACA", "GCATGCU")

# Ejemplos aleatorios
def random_dna(n):
    return "".join(random.choice("ACGT") for _ in range(n))

test_algorithms(random_dna(6), random_dna(6))
test_algorithms(random_dna(8), random_dna(5))