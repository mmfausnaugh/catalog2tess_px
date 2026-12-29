"""Download transients from the TNS search page.  Standard library only."""
import csv
import io
import time
import urllib.error
import urllib.parse
import urllib.request

URL = 'https://www.wis-tns.org/search'
USER_AGENT = 'tns_marker{"tns_id":54047,"type": "bot", "name":"tess1"}'
RADIUS_DEG = 20
PAGE_SIZE = 50   #TNS sends at most 50 rows per page, even if asked for more
MAX_PAGES = 200
PAUSE = 31.0     #seconds between requests, to stay under the TNS rate limit
RETRIES = 4
COLUMNS = ('ID', 'Name', 'RA', 'DEC', 'Obj. Type', 'Redshift', 'Host Name',
           'Host Redshift', 'Reporting Group/s', 'Disc. Internal Name',
           'Discovery Mag/Flux', 'Discovery Filter', 'Discovery Date (UT)',
           'Discovery Bibcode')


class TNSError(Exception):
    pass


_last_request = [None]


def _post(url, api_key):
    """POST with a pause between calls, and retries if TNS is busy or down."""
    request = urllib.request.Request(
        url, data=urllib.parse.urlencode({'api_key': api_key}).encode(),
        headers={'User-Agent': USER_AGENT})

    for attempt in range(RETRIES):
        if _last_request[0] is not None:
            time.sleep(max(0.0, _last_request[0] + PAUSE - time.monotonic()))
        wait = PAUSE * attempt
        try:
            with urllib.request.urlopen(request, timeout=300) as response:
                return response.read().decode('utf-8', 'replace')
        except urllib.error.HTTPError as e:
            if e.code != 429 and e.code < 500:
                raise TNSError('TNS refused the request: HTTP {}'.format(e.code))
            error = 'HTTP {}'.format(e.code)
            reset = e.headers.get('x-rate-limit-reset', '')
            if reset.isdigit():
                wait = min(int(reset) + 1, 3600)
        except OSError as e:     #no network, time out, dropped connection
            error = str(e)
        finally:
            _last_request[0] = time.monotonic()
        if attempt < RETRIES - 1:
            print('  {}, trying again'.format(error), flush=True)
            time.sleep(wait)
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
    for page in range(MAX_PAGES):
        query = urllib.parse.urlencode({
            'date_start[date]': date_start.isoformat(),
            'date_end[date]': date_end.isoformat(),
            'ra': ra, 'decl': dec, 'radius': RADIUS_DEG, 'coords_unit': 'deg',
            'num_page': PAGE_SIZE, 'page': page, 'format': 'tsv'})
        rows = parse_tsv(_post(URL + '?' + query, api_key))
        n_before = len(found)
        found.update((r['ID'], r) for r in rows)
        if len(rows) < PAGE_SIZE or len(found) == n_before:
            return list(found.values())
    raise TNSError('more than {} pages of results'.format(MAX_PAGES))
