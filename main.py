import sys
from parcer import read_reads_from_file
from de_bruijn import DeBruijn

if len(sys.argv) < 4:
  print(f"Correct usage: {sys.argv[0]} <input filename> <contigs filename> <gfa filename> <params>", file=sys.stderr)
else:
  input_filename = sys.argv[1]
  contigs_filename = sys.argv[2]
  gfa_filename = sys.argv[3]

  k = 20
  min_cov = 2
  tip_len = 5

  for param in sys.argv[4:]:
    match param.split(':'):
      case ["k", value]:
        k = int(value)
      case ["mcov", value]:
        min_cov = int(value)
      case ["tip_len", value]:
        tip_len = int(value)
      case _:
        print("Unknown parameter:", param, file=sys.stderr)

  reads = read_reads_from_file(input_filename)

  g = DeBruijn(k=k)
  g.add_list_reads(reads)

  g.clean(min_cov=min_cov, tip_len=tip_len)

  g.save_fasta(contigs_filename)
  g.save_gfa(gfa_filename)