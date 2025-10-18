from pathlib import Path
import argparse

def parseBlosumFile(fp: str) -> dict[str, dict[str, int]]:
    
    filepath = Path(fp)
    
    if filepath.is_file():
        try:
            with open(filepath, 'r') as f:
                
                # Read the blosum matrix file, and craft a matrix
                file_contents = f.read()
                rows = []
                symbols = []
                
                for line in file_contents.splitlines():
                    line = line.strip()
                    
                    if line.startswith(("#", ";")):
                        continue
                    
                    if not symbols:
                        symbols = [s for s in line.split() if s != "*"]
                        continue
                    
                    parts = line.split()
                    
                    if parts[0] == "*":
                        continue
                    
                    rows.append((parts[0], list(map(int, parts[1:]))))
                    
                matrix = {s : {} for s in symbols}
                for _, (sym, vals) in enumerate(rows):
                    for i, j in enumerate(symbols):
                        matrix[sym][j] = vals[i]
                        
                return matrix  
                    
        except IOError as e:
                print(f"Error occured in reading the file")
                return None
        
    else:
        print(f"No valid file found at {filepath}")
        return None
    
def performAlignment(proteinA: str, proteinB: str, subMatrix: dict[str, dict[str, int]], gapPenalty: int) -> tuple[int, str, str]:
    aLen = len(proteinA)
    bLen = len(proteinB)
    
    scores = [[0] * (bLen + 1) for _ in range(aLen + 1)]
    traceback = [[""] * (bLen + 1) for _ in range(aLen + 1)]
    
    scores[0][0] = 0
    
    # default along the first row
    for i in range(1, aLen + 1):
        scores[i][0] = scores[i - 1][0] + gapPenalty
        traceback[i][0] = "Up"
        
    # default along the first column
    for i in range(1, bLen + 1):
        scores[0][i] = scores[0][i - 1] + gapPenalty
        traceback[0][i] = "Left"
        
    
    # Now do the dp calculation
    for i in range(1, aLen + 1):
        symbolA = proteinA[i - 1]
        for j in range(1, bLen + 1):
            symbolB = proteinB[j - 1]
            
            subVal = subMatrix[symbolA][symbolB]
            
            bothMatch = scores[i - 1][j - 1] + subVal # Diagonal
            delete = scores[i - 1][j] + gapPenalty # Up (gap in B)
            insert = scores[i][j - 1] + gapPenalty # Left (gap in A)
            
            scores[i][j] = max(bothMatch, delete, insert)
            
            if bothMatch >= delete and bothMatch >= insert:
                traceback[i][j] = "Diag"
            elif delete >= insert:
                traceback[i][j] = "Up"
            else:
                traceback[i][j] = "Left"
                
    # Perform the traceback
    i, j = aLen, bLen
    alignedA, alignedB = [], []
    
    while i > 0 or j > 0:
        if i > 0 and j > 0 and traceback[i][j] == "Diag":
            alignedA.insert(0, proteinA[i-1])
            alignedB.insert(0, proteinB[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or traceback[i][j] == "Up"):
            alignedA.insert(0, proteinA[i-1])
            alignedB.insert(0, '-')
            i -= 1
        else:
            alignedB.insert(0, proteinB[j-1])
            alignedA.insert(0, '-')
            j -= 1
            
    finalScore = scores[aLen][bLen]
    joinedA = ''.join(alignedA)
    joinedB = ''.join(alignedB)
        
    return (finalScore, joinedA, joinedB)
        
        
def read_fasta(filename: str) -> str:
    with open(filename, "r") as f:
        lines = f.readlines()
    seq = "".join(line.strip() for line in lines if not line.startswith(">"))
    return seq
    
    
if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(
        description="Needleman–Wunsch global alignment using a BLOSUM matrix."
    )
    parser.add_argument("seqA", help="Path to the first protein FASTA file.")
    parser.add_argument("seqB", help="Path to the second protein FASTA file.")
    parser.add_argument(
        "-m", "--matrix", default="blosum.txt",
        help="Path to the substitution matrix file (default: blosum.txt)."
    )
    parser.add_argument(
        "-g", "--gap", type=int, default=-5,
        help="Gap penalty (default: -5)."
    )
    args = parser.parse_args()

    matrix = parseBlosumFile(args.matrix)
    if matrix is None:
        raise SystemExit("Failed to load substitution matrix.")

    # Load sequences
    if not Path(args.seqA).is_file() or not Path(args.seqB).is_file():
        raise SystemExit("Error: one or both FASTA files not found.")
    seqA = read_fasta(args.seqA)
    seqB = read_fasta(args.seqB)

    # Run alignment
    score, alignedA, alignedB = performAlignment(seqA, seqB, matrix, args.gap)

    print(f"\nAlignment score: {score}\n")
    print(alignedA)
    print(alignedB)