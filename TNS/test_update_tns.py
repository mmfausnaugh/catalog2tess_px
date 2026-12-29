"""python TNS/test_update_tns.py    (no network needed)"""
import os
import sys
import tempfile
import unittest
from datetime import date

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tns_list
import tns_query
import update_tns


def tns_row(name='AT 2026abc', obj_type='', redshift='', mag='19.5', remarks=''):
    row = [''] * 26
    row[0], row[1], row[2], row[3] = name, name, '01:00:00.0', '-20:00:00.0'
    row[4], row[5], row[8], row[12] = obj_type, redshift, 'ZTF, ATLAS', 'ZTF26a, ATLAS26b'
    row[18], row[19], row[20], row[22] = mag, 'g-ZTF', '2026-12-01 01:02:03.000', remarks
    return row


def tsv(*rows):
    header = ['ID', 'Name'] + ['x'] * 24
    return ''.join('\t'.join('"%s"' % v for v in r) + '\r\n' for r in [header] + list(rows))


class TestUpdate(unittest.TestCase):

    def test_parse(self):
        #a url or @ in the remarks must not lose the transient
        rows = tns_query.parse_tsv(tsv(tns_row(remarks='see http://a.b, me@c.d')))
        self.assertEqual(len(rows), 1)
        self.assertEqual(tns_query.parse_tsv(tsv()), [])
        with self.assertRaises(tns_query.TNSError):
            tns_query.parse_tsv('<html>Too many requests</html>')

    def test_search_reads_all_pages(self):
        pages = [tsv(tns_row('AT 1a'), tns_row('AT 1b')), tsv(tns_row('AT 1c')), tsv()]
        original = tns_query._post
        tns_query._post = lambda url, key: pages.pop(0)
        try:
            found = tns_query.search(1, 2, date(2026, 1, 1), date(2026, 2, 1), 'key')
        finally:
            tns_query._post = original
        self.assertEqual([r[1] for r in found], ['AT 1a', 'AT 1b', 'AT 1c'])

    def test_merge_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, 's01', 'list.txt')
            both = [tns_row(), tns_row('AT 2026xyz', mag='')]
            self.assertEqual(tns_list.update_file(path, both), (2, 0))
            self.assertEqual(tns_list.update_file(path, both), (0, 0))
            new = tns_row('SN 2026abc', 'SN Ia', '0.05')
            self.assertEqual(tns_list.update_file(path, [new]), (0, 1))
            with open(path) as fin:
                lines = [l.split() for l in fin][1:]
            self.assertEqual([l[1] for l in lines], ['2026abc', '2026xyz'])
            self.assertEqual((lines[0][0], lines[0][8], lines[0][11]), ('SN', 'SNIa', '0.05'))
            self.assertEqual([len(l) for l in lines], [15, 15])

    def test_sectors(self):
        dates = update_tns.sector_dates()
        self.assertEqual(update_tns.due_sectors(dates, date(2026, 12, 29)), [109, 110, 111, 112])
        self.assertIn(113, update_tns.due_sectors(dates, date(2027, 1, 20)))
        original = dict(update_tns.sector_times)
        try:   #an open ended last sector must not search for ever
            update_tns.sector_times['s112'] = [4397.0, 6000]
            self.assertEqual(update_tns.sector_dates()[112][1], date(2027, 1, 17))
        finally:
            update_tns.sector_times.clear()
            update_tns.sector_times.update(original)


if __name__ == '__main__':
    unittest.main()
