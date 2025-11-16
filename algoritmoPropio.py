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


# Ejemplo de uso (con las mismas secuencias que Needleman-Wunsch)
seq_a = "AGCGTTA"
seq_b = "ACGTGA"

a1, a2 = greedy_lookahead_alignment(seq_a, seq_b)
print("Alineamiento voraz:")
print(a1)
print(a2)

def compute_score(aligned1, aligned2, match=1, mismatch=-1, gap=-2):
    score = 0
    for a, b in zip(aligned1, aligned2):
        if a == "-" or b == "-":
            score += gap
        elif a == b:
            score += match
        else:
            score += mismatch
    return score
