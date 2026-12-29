"""Read and write the sector*_cam*_transients.txt lists.

Same columns as TNS_scraper.py writes, and as catalogs/TNS.py reads.
"""
import os

HEADER = '#%-6s %-8s %-15s %-25s %-14s %-14s %-22s %-15s %-7s %-22s %-12s %-40s %-12s %-25s\n' % (
    'prefix', 'name', 'group', 'internal_name', 'RA', 'DEC', 'Discovery Time',
    'Type', 'Mag', 'Filter', 'Redshift', 'Host Galaxy', 'Host Redshift', 'bibcode')
ROW = '%6s %8s %35s %25s %14s %14s %22s %15s %7s %22s %12s %40s %12s %25s\n'


def _clean(value, default, space=''):
    #the lists are split on white space, and # starts a comment
    value = value.strip().replace(', ', ',').replace('#', '')
    return space.join(value.split()) or default


def _redshift(value):
    return float(value) if value.strip() else -99


def format_row(d):
    """Turn one row of the TNS tsv into (name, line of the list)."""
    prefix, name = d[1].split()
    return name, ROW % (
        prefix, name, _clean(d[8], 'None', '_'), _clean(d[12], 'None', '-'),
        d[2], d[3], d[20].strip(), _clean(d[4], 'Unclassified'),
        _clean(d[18], 'nan'), _clean(d[19], 'None'), _redshift(d[5]),
        _clean(d[6], 'None'), _redshift(d[7]), _clean(d[24], 'None'))


def merge(lines, rows):
    """Merge TNS rows into the lines of a list.

    Known transients are refreshed in place, so new classifications replace
    AT/Unclassified.  New ones go at the end.  Nothing is ever removed.
    Returns the lines, the number added, and the number changed.
    """
    fresh = dict(format_row(r) for r in rows)
    merged, changed = [], 0
    for line in lines:
        fields = line.split()
        if fields and not line.startswith('#') and fields[1] in fresh:
            new = fresh.pop(fields[1])
            changed += new.split() != fields
            line = new if new.split() != fields else line
        merged.append(line)
    return merged + list(fresh.values()), len(fresh), changed


def update_file(path, rows):
    """Merge TNS rows into the file at path.  Returns (n_added, n_changed)."""
    lines = [HEADER]
    if os.path.isfile(path):
        with open(path) as fin:
            lines = [l if l.endswith('\n') else l + '\n' for l in fin]
    merged, added, changed = merge(lines, rows)
    if added or changed or not os.path.isfile(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        #write aside then rename, so that a crash cannot leave half a list
        with open(path + '.part', 'w') as fout:
            fout.writelines(merged)
        os.replace(path + '.part', path)
    return added, changed
