from collections import defaultdict

from parcer import Read


class DeBruijn:
  def __init__(self, k=50):
    self.k = k
    self.edges = defaultdict(lambda: defaultdict(int))

  def add_read(self, read: Read) -> None:
    seq = read.seq

    if len(seq) < self.k + 1:
      return

    for i in range(len(seq) - self.k):
      a = seq[i:i + self.k]
      b = seq[i + 1:i + self.k + 1]
      self.edges[a][b] += 1

  def add_list_reads(self, reads: list[Read]) -> None:
    for read in reads:
      self.add_read(read)

  def coverage(self, a: str, b: str) -> int:
    return self.edges[a][b]

  def delete_edge(self, a: str, b: str) -> None:
    if a in self.edges and b in self.edges[a]:
      del self.edges[a][b]
      if not self.edges[a]:
        del self.edges[a]

  def get_counting(self):
    in_count = defaultdict(int)
    out_count = defaultdict(int)

    for a in self.edges:
      for b in self.edges[a]:
        out_count[a] += 1
        in_count[b] += 1

    return in_count, out_count

  def clean(self, min_cov=2, tip_len=5):
    to_delete = []
    for a in self.edges:
      for b in self.edges[a]:
        if self.coverage(a, b) < min_cov:
          to_delete.append((a, b))

    for a, b in to_delete:
      self.delete_edge(a, b)
    self.remove_tips(max_len=tip_len)

  def remove_tips(self, max_len=5):
    in_count, out_count = self.get_counting()
    to_delete = []
    for start in self.edges:
      if in_count[start] == 0:
        cur = start
        path = []
        while cur in self.edges and len(self.edges[cur]) == 1:
          next_node = next(iter(self.edges[cur]))
          path.append((cur, next_node))
          cur = next_node
          if len(path) > max_len:
            break

        if len(path) <= max_len:
          to_delete.extend(path)

    for a, b in to_delete:
      self.delete_edge(a, b)

  def get_contigs(self):
    in_count, out_count = self.get_counting()
    processed = set()
    contigs = []
    for a in self.edges:
      if in_count[a] != 1 or out_count[a] != 1:
        for b in self.edges[a]:
          if (a, b) in processed: continue

          seq = a + b[-1]
          processed.add((a, b))
          cur = b
          while cur in self.edges and len(self.edges[cur]) == 1:
            next_node = next(iter(self.edges[cur]))

            if (cur, next_node) in processed:
              break

            seq += next_node[-1]
            processed.add((cur, next_node))
            cur = next_node

          contigs.append(seq)

    return contigs

  def save_fasta(self, filename):
    contigs = self.get_contigs()

    with open(filename, "w") as f:
      for i, seq in enumerate(contigs):
        f.write(f">contig_{i}\n")
        f.write(seq + "\n")

  def save_gfa(self, filename):
    with open(filename, "w") as f:
      f.write("H\tVN:Z:1.0\n")

      nodes = set(self.edges.keys())
      for a in self.edges:
        for b in self.edges[a]:
          nodes.add(b)

      node_to_id = {node: i + 1 for i, node in enumerate(nodes)}
      for node, node_id in node_to_id.items():
        f.write(f"S\t{node_id}\t{node}\n")

      for a in self.edges:
        for b in self.edges[a]:
          f.write(f"L\t{node_to_id[a]}\t+\t{node_to_id[b]}\t+\t{self.k - 1}M\tKC:i:{self.coverage(a, b)}\n")
