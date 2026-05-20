import sys
from collections import defaultdict


def parse_spectrum(path):
    entries = []
    header = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line.split()[0]
            else:
                entries.append((header, line))
                header = None
    return entries


def build_graph(entries):
    adj = defaultdict(list)
    indeg = defaultdict(int)
    outdeg = defaultdict(int)
    for _, kmer in entries:
        u, v = kmer[:-1], kmer[1:]
        adj[u].append(v)
        outdeg[u] += 1
        indeg[v] += 1
    for u in adj:
        adj[u].sort(reverse=True)
    return adj, indeg, outdeg


def find_start(adj, indeg, outdeg):
    nodes = set(adj.keys()) | set(indeg.keys())
    for n in nodes:
        if outdeg[n] - indeg[n] == 1:
            return n
    for n in nodes:
        if outdeg[n] > 0:
            return n
    return None


def eulerian_path(adj, start):
    local = {k: list(v) for k, v in adj.items()}
    stack = [start]
    path = []
    while stack:
        v = stack[-1]
        if local.get(v):
            stack.append(local[v].pop())
        else:
            path.append(stack.pop())
    path.reverse()
    return path


def assemble(spectrum_path, answers_path):
    entries = parse_spectrum(spectrum_path)
    adj, indeg, outdeg = build_graph(entries)
    start = find_start(adj, indeg, outdeg)
    path = eulerian_path(adj, start)

    kmer_to_headers = defaultdict(list)
    for header, kmer in entries:
        kmer_to_headers[kmer].append(header)

    ordered = []
    for i in range(len(path) - 1):
        kmer = path[i] + path[i + 1][-1]
        bucket = kmer_to_headers.get(kmer)
        if bucket:
            ordered.append(bucket.pop(0))

    with open(answers_path, "w") as f:
        for h in ordered:
            f.write(h + "\n")


def main():
    if len(sys.argv) != 3:
        print("Usage: python project2a.py <spectrum.fasta> <answers.txt>")
        sys.exit(1)
    assemble(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
