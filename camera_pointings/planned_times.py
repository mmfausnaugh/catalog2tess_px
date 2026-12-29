"""Planned sector start dates, for sectors that are not yet in
catalogs/catalog.py (or only have a placeholder end time there).

Only used to decide which sectors to query on TNS, where a day of error is
harmless.  Do not use these for anything that needs as-flown times.

Source: https://heasarc.gsfc.nasa.gov/docs/tess/sector.html (Dec 2026)
"""
from datetime import date

#each sector ends when the next one starts
planned_starts = {
    108: date(2026, 9, 7),   109: date(2026, 10, 5),  110: date(2026, 10, 31),
    111: date(2026, 11, 26), 112: date(2026, 12, 22), 113: date(2027, 1, 17),
    114: date(2027, 2, 13),  115: date(2027, 3, 14),  116: date(2027, 4, 12),
    117: date(2027, 5, 10),  118: date(2027, 6, 7),   119: date(2027, 7, 3),
    120: date(2027, 7, 29),  121: date(2027, 8, 23),  122: date(2027, 9, 19),
    123: date(2027, 10, 17), 124: date(2027, 11, 15), 125: date(2027, 12, 14),
    126: date(2028, 1, 11),  127: date(2028, 2, 7),   128: date(2028, 3, 4),
    129: date(2028, 3, 30),  130: date(2028, 4, 25),  131: date(2028, 5, 22),
    132: date(2028, 6, 19),  133: date(2028, 7, 18),  134: date(2028, 8, 16),
}
last_planned_end = date(2028, 9, 13)
