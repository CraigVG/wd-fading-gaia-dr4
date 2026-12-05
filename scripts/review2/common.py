from pathlib import Path
from dataclasses import dataclass
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'figures' / 'review2'
DATA = ROOT / 'data' / 'inputs' / 'expand'
RECEIPTS = ROOT / 'data' / 'review2'
@dataclass(frozen=True)
class Target:
    name: str
    sid: int
    ra: float
    dec: float
    window: tuple
targets = [
    Target('0558',2992629136205665152,89.714772,-14.820790,(57599,57784)),
    Target('0738',5715469077082604032,114.717209,-20.418226,(58357,58535)),
    Target('0514',207188917421015808,78.730658,42.217498,(57781,58208)),
]
