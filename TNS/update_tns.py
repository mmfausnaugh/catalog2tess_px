#!/usr/bin/env python
"""Update the TNS lists of the sectors that are still collecting transients.

    python update_tns.py                 #sectors picked from today's date
    python update_tns.py 107 108         #these sectors
    python update_tns.py --dry-run       #only print what would be searched

Can be run from any directory.  See README.md for running it on a schedule.
"""
import argparse
import fcntl
import os
import subprocess
import sys
import time
from datetime import date, datetime, timedelta

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from camera_pointings import cam_pointings
from camera_pointings.planned_times import planned_starts, last_planned_end
from catalogs.catalog import sector_times
import tns_list
import tns_query

#same search window as TNS_scraper.py
DAYS_BEFORE = 5      #before sector start, for follow up
DAYS_AFTER = 30      #after sector end, for precovery
#keep checking this long after the window closes, for late reports and
#classifications
DAYS_EXTRA = 30
MAX_SECTOR_DAYS = 60 #anything longer in sector_times is a placeholder

KEY_FILE = os.path.join(HERE, 'api_key.txt')
STAMP_FILE = os.path.join(HERE, '.last_update')
CAMERAS = [cam_pointings.cam1, cam_pointings.cam2,
           cam_pointings.cam3, cam_pointings.cam4]


def tjd_to_date(tjd):
    return (datetime(2014, 12, 8, 12) + timedelta(days=tjd)).date()


def sector_dates():
    """{sector: (start, end)}: catalog.py where usable, else planned dates."""
    dates = {s: (start, planned_starts.get(s + 1, last_planned_end))
             for s, start in planned_starts.items()}
    for key, (start, end) in sector_times.items():
        if 0 < end - start < MAX_SECTOR_DAYS or int(key[1:]) not in dates:
            dates[int(key[1:])] = (tjd_to_date(start), tjd_to_date(end))
    return dates


def search_window(start, end):
    return start - timedelta(DAYS_BEFORE), end + timedelta(DAYS_AFTER)


def due_sectors(dates, today):
    due = []
    for sector in sorted(dates):
        first, last = search_window(*dates[sector])
        if first <= today <= last + timedelta(DAYS_EXTRA):
            due.append(sector)
    return due


def updated_within(days):
    try:
        return 0 <= time.time() - os.path.getmtime(STAMP_FILE) < days * 86400
    except FileNotFoundError:
        return False


def update_sector(sector, dates, today, api_key, outdir):
    """Update the four cameras.  Returns a list of error messages."""
    first, last = search_window(*dates[sector])
    errors = []
    for number, pointings in enumerate(CAMERAS, 1):
        label = 'sector {} camera {}'.format(sector, number)
        path = os.path.join(outdir, 's{:02d}'.format(sector),
                            'sector{}_cam{}_transients.txt'.format(sector, number))
        ra, dec = pointings[sector - 1]
        try:
            rows = tns_query.search(ra, dec, first, min(last, today), api_key)
            added, changed = tns_list.update_file(path, rows)
            print('{}: {} on TNS, {} added, {} changed'.format(
                label, len(rows), added, changed), flush=True)
        except (tns_query.TNSError, OSError, ValueError) as e:
            print('{}: FAILED, {}'.format(label, e), flush=True)
            errors.append(label)
    return errors


def notify(message):
    """macOS notification, because nobody watches a scheduled job."""
    if sys.platform == 'darwin':
        subprocess.call(['/usr/bin/osascript', '-e',
                         'display notification "{}" with title "TNS update"'.format(message)])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('sectors', nargs='*', type=int)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--outdir', default=HERE, help='write the lists here instead')
    parser.add_argument('--if-older-than', type=float, metavar='DAYS',
                        help='do nothing if the last full update is more recent')
    parser.add_argument('--notify', action='store_true',
                        help='show a macOS notification if something fails')
    args = parser.parse_args()

    if args.if_older_than and updated_within(args.if_older_than):
        return 0

    today = date.today()
    dates = sector_dates()
    sectors = args.sectors or due_sectors(dates, today)
    unknown = [s for s in sectors if s not in dates or s > len(CAMERAS[0])]
    problem = None
    if unknown:
        problem = 'no dates or pointings for sector {}'.format(unknown)
    elif not sectors:
        problem = 'no sectors to update, add new ones to planned_times.py'
    if problem:
        print(problem)
        if args.notify:
            notify(problem)
        return 1

    print('{:%Y-%m-%d %H:%M} updating sectors {}'.format(datetime.now(), sectors), flush=True)
    if args.dry_run:
        for s in sectors:
            print('sector {}: discovered {} to {}'.format(s, *search_window(*dates[s])))
        return 0

    #only one update at a time
    lock = open(os.path.join(HERE, '.update_lock'), 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print('another update is running')
        return 1

    started = time.time()
    try:
        with open(KEY_FILE) as fin:
            api_key = fin.read().strip()
        errors = []
        for s in sectors:
            errors += update_sector(s, dates, today, api_key, args.outdir)
    except Exception as e:
        if args.notify:
            notify('stopped: {}'.format(type(e).__name__))
        raise

    if errors:
        print('failed: ' + ', '.join(errors))
        if args.notify:
            notify('{} of {} cameras failed'.format(len(errors), 4 * len(sectors)))
        return 1
    #a manual run of some sectors is not a full update
    if not args.sectors and args.outdir == HERE:
        with open(STAMP_FILE, 'w'):
            pass
        os.utime(STAMP_FILE, (started, started))
    print('done')
    return 0


if __name__ == '__main__':
    sys.exit(main())
