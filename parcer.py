import collections
from dataclasses import dataclass


# Класс для прочтений
@dataclass
class Read:
  name: str = ""
  seq: str = ""
  separator: str = ""
  quality: str = ""

  def length(self) -> int:
    return len(self.seq)

  # Получение количества GC нуклеотидов
  def get_gc(self) -> int:
    num_gc_char = 0
    for char in self.seq:
      if char == "C" or char == "G":
        num_gc_char += 1
    return num_gc_char

  # Получения Phred по номеру позиции (считается, что позиции с 1)
  def get_phred(self, pos: int) -> int:
    SHIFT = 33
    return ord(self.quality[pos - 1]) - SHIFT if len(self.quality) >= pos else 0

  # Реализация тримминга
  def trim(self, width: int, quality: float):
    if width > self.length(): return Read()

    q = collections.deque()
    sum_quality = 0
    for i in range(width):
      qual = self.get_phred(i + 1)
      sum_quality += qual
      q.append(qual)
    ind = width
    while ind < self.length() and sum_quality / width > quality:
      qual = self.get_phred(ind + 1)
      sum_quality += qual
      q.append(qual)
      qual = q.popleft()
      sum_quality -= qual
      ind += 1
    if sum_quality / width <= quality:
      if ind != width:
        for i in range(width):
          if self.get_phred(ind - i) >= quality:
            return Read(seq=self.seq[:ind - i], quality=self.quality[:ind - i])
      return Read(seq=self.seq[:ind - width], quality=self.quality[:ind - width])
    return self


# Парсинг прочтений из входного файла
def read_reads_from_file(filename: str) -> list[Read]:
  list_reads = []
  with open(filename) as f:
    read = Read()
    for ind, line in enumerate(f, start=1):
      line = line.strip()
      match ind % 4:
        case 1:
          read.name = line
        case 2:
          read.seq = line
        case 3:
          read.separator = line
        case _:
          read.quality = line
          list_reads.append(read)
          read = Read()
  return list_reads
