"""Download transients from the TNS search page.  Standard library only."""
import csv
import io
import time
import urllib.error
import urllib.parse
import urllib.request

import tns_rate

URL = 'https://www.wis-tns.org/search'
USER_AGENT = 'tns_marker{"tns_id":54047,"type": "bot", "name":"tess1"}'
RADIUS_DEG = 20
#the documented maximum is 100 rows per page, but TNS has been seen to send 50
PAGE_SIZE = 100
MIN_FULL_PAGE = 50
MAX_PAGES = 200
RETRY_PAUSE = 30.0   #seconds, longer each time, if TNS is down
RETRIES = 4
COLUMNS = ('ID', 'Name', 'RA', 'DEC', 'Obj. Type', 'Redshift', 'Host Name',
           'Host Redshift', 'Reporting Group/s', 'Disc. Internal Name',
           'Discovery Mag/Flux', 'Discovery Filter', 'Discovery Date (UT)',
           'Discovery Bibcode')


class TNSError(Exception):
    pass


_next_request = [None]     #earliest time for the next request


def _pause(seconds):
    _next_request[0] = time.monotonic() + seconds


def _post(url, api_key):
    """POST at the rate TNS allows, with retries if it is busy or down."""
    request = urllib.request.Request(
        url, data=urllib.parse.urlencode({'api_key': api_key}).encode(),
        headers={'User-Agent': USER_AGENT})

    for attempt in range(1, RETRIES + 1):
        if _next_request[0] is None:
            _next_request[0] = time.monotonic()
            first = True
        else:
            first = False
            time.sleep(max(0.0, _next_request[0] - time.monotonic()))
        try:
            with urllib.request.urlopen(request, timeout=300) as response:
                text = response.read().decode('utf-8', 'replace')
            _pause(tns_rate.wait_time(response.headers))
            if first:
                print('TNS limits: ' + tns_rate.describe(response.headers), flush=True)
            return text
        except urllib.error.HTTPError as e:
            error = 'HTTP {}'.format(e.code)
            wait = tns_rate.wait_time(e.headers, refused=e.code == 429)
            if e.code != 429:
                wait = max(wait, RETRY_PAUSE * attempt)
            _pause(wait)
            if e.code != 429 and e.code < 500:
                raise TNSError('TNS refused the request: ' + error)
        except OSError as e:     #no network, time out, dropped connection
            error = str(e)
            _pause(RETRY_PAUSE * attempt)
        if attempt < RETRIES:
            print('  {}, trying again'.format(error), flush=True)
    raise TNSError('no answer from TNS after {} tries: {}'.format(RETRIES, error))


def parse_tsv(text):
    """Return the rows of a TNS tsv page, as dictionaries keyed by column name."""
    if not text.strip():
        return []
    reader = csv.DictReader(io.StringIO(text), delimiter='\t')
    #an error page, or a change of format, must not look like "no transients"
    if not set(COLUMNS) <= set(reader.fieldnames):
        raise TNSError('unexpected answer from TNS: ' + repr(text[:80]))
    return list(reader)


def search(ra, dec, date_start, date_end, api_key):
    """All transients within 20 deg of ra, dec, discovered between the dates."""
    found = {}
    full_page = MIN_FULL_PAGE
    for page in range(MAX_PAGES):
        query = urllib.parse.urlencode({
            'date_start[date]': date_start.isoformat(),
            'date_end[date]': date_end.isoformat(),
            'ra': ra, 'decl': dec, 'radius': RADIUS_DEG, 'coords_unit': 'deg',
            'num_page': PAGE_SIZE, 'page': page, 'format': 'tsv'})
        rows = parse_tsv(_post(URL + '?' + query, api_key))
        n_before = len(found)
        found.update((r['ID'], r) for r in rows)
        if len(rows) < full_page or len(found) == n_before:
            return list(found.values())
        full_page = len(rows)
    raise TNSError('more than {} pages of results'.format(MAX_PAGES))
