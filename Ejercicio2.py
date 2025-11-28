from Bio.Align import PairwiseAligner
import random

def generar_adn(longitud):
    return "".join(random.choice("ACGT") for _ in range(longitud))

seq1 = generar_adn(random.randint(5,12))
seq2 = generar_adn(random.randint(5,12))

print("Secuencia 1:", seq1)
print("Secuencia 2:", seq2)

aligner = PairwiseAligner()
aligner.mode = "global"

aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -2

# Obtención del alineamiento óptimo
alignments = aligner.align(seq1, seq2)

best = alignments[0]

print("\nMejor alineamiento encontrado:")
print(best)

print("Puntuación del alineamiento:", best.score)

