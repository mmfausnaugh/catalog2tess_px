"""Work out how long to wait between TNS requests, from what TNS reports.

TNS counts requests in a running 60 second window.  Every answer says how many
are left, and cone searches also have a smaller limit of their own:
https://www.wis-tns.org/comment/528
"""
FALLBACK = 31.0  #seconds between requests, if TNS does not report its limits
SPARE = 1        #requests to leave unused in each window
MAX_WAIT = 3600.0


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def wait_time(headers, refused=False):
    """Seconds to wait before the next request.

    headers are those of the last answer, None if there was no answer.
    refused is True if that answer was "too many requests".
    """
    waits = []
    for kind in ('x-rate-limit', 'x-cone-rate-limit'):
        left = _number((headers or {}).get(kind + '-remaining'))
        reset = _number((headers or {}).get(kind + '-reset'))
        if reset is None:
            continue
        if refused or left is None or left <= SPARE:
            waits.append(min(max(reset, 0) + 1, MAX_WAIT))
        else:
            waits.append(0.0)
    if refused:
        #a whole window, if TNS does not say when to come back
        return max(waits) if waits else 61.0
    return max(waits) if waits else FALLBACK


def describe(headers):
    """The limits as TNS reported them, for the log."""
    limits = ['{}={}'.format(k.lower(), v) for k, v in (headers or {}).items()
              if 'rate-limit' in k.lower()]
    return ', '.join(limits) or 'not reported, waiting {:.0f} s each time'.format(FALLBACK)
