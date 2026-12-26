import sys
import glob
import itertools

fas_files = sorted(glob.glob("*.fas") + glob.glob("*.fa") + glob.glob("*.fasta"))
if len(fas_files) < 2:
    sys.exit("Error: Need at least 2 FASTA files in the current directory.")

mode = sys.argv[1] if len(sys.argv) > 1 else "ref"

with open("pairs.tsv", "w") as out:
    if mode == "all":
        # All unique pairwise combinations (N*(N-1)/2; e.g., 48 files = 1,128 pairs)
        pairs = list(itertools.combinations(fas_files, 2))
        for f1, f2 in pairs:
            out.write(f"{f1}\t{f2}\tAll-vs-All\n")
        print(f"Generated {len(pairs)} all-vs-all pairs in pairs.tsv.")
    else:
        # Reference vs. All (uses either a specified reference filename or the first sorted file)
        ref = sys.argv[2] if len(sys.argv) > 2 else fas_files[0]
        if ref not in fas_files:
            matches = [f for f in fas_files if ref in f]
            if not matches:
                sys.exit(f"Error: Reference '{ref}' not found.")
            ref = matches[0]
        queries = [f for f in fas_files if f != ref]
        for q in queries:
            out.write(f"{ref}\t{q}\tRef-vs-Query\n")
        print(f"Generated {len(queries)} pairs anchored to reference '{ref}' in pairs.tsv.")
