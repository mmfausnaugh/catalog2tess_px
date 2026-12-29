#!/usr/bin/env python
"""Run update_tns.py about twice per week on a Mac, with launchd.

    python schedule_tns.py install       #also use this to change the schedule
    python schedule_tns.py status
    python schedule_tns.py uninstall

Install with the python that normally runs these scripts: the job uses the same one.
"""
import os
import plistlib
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LABEL = 'catalog2tess.tns-update'
PLIST = os.path.expanduser('~/Library/LaunchAgents/{}.plist'.format(LABEL))
LOG = os.path.expanduser('~/Library/Logs/tns_update.log')
DOMAIN = 'gui/{}'.format(os.getuid())

#launchd starts the job every day at HOUR, or when the Mac next wakes up.  The
#job stops at once if the last good update is younger than MIN_DAYS.  So it
#updates every third day, and a failed or missed update is tried the next day.
HOUR = 10
MIN_DAYS = 2.5


def job():
    return {
        'Label': LABEL,
        #caffeinate keeps the Mac from idle sleep until the update is done
        'ProgramArguments': ['/usr/bin/caffeinate', '-i', sys.executable, '-u',
                             os.path.join(HERE, 'update_tns.py'), '--notify',
                             '--if-older-than', str(MIN_DAYS)],
        'WorkingDirectory': HERE,
        'StartCalendarInterval': {'Hour': HOUR, 'Minute': 0},
        'StandardOutPath': LOG,
        'StandardErrorPath': LOG,
    }


def launchctl(*args, **kwargs):
    return subprocess.call(['/bin/launchctl'] + list(args), **kwargs)


def uninstall():
    launchctl('bootout', '{}/{}'.format(DOMAIN, LABEL), stderr=subprocess.DEVNULL)
    if os.path.exists(PLIST):
        os.remove(PLIST)


def install():
    if not os.path.isfile(os.path.join(HERE, 'api_key.txt')):
        sys.exit('put your TNS key in {}/api_key.txt first'.format(HERE))
    #fails here, not in the background, if this python lacks a package
    subprocess.check_call([sys.executable, os.path.join(HERE, 'update_tns.py'), '--dry-run'])
    uninstall()
    for path in (PLIST, LOG):
        os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(PLIST, 'wb') as fout:
        plistlib.dump(job(), fout)
    if launchctl('bootstrap', DOMAIN, PLIST):
        sys.exit('launchd did not accept the job')
    print('installed, log is {}'.format(LOG))


def status():
    launchctl('print', '{}/{}'.format(DOMAIN, LABEL))
    if os.path.exists(LOG):
        subprocess.call(['/usr/bin/tail', '-n', '25', LOG])


if __name__ == '__main__':
    commands = {'install': install, 'status': status, 'uninstall': uninstall}
    if len(sys.argv) != 2 or sys.argv[1] not in commands:
        sys.exit(__doc__)
    if sys.platform != 'darwin':
        sys.exit('launchd only exists on macOS')
    commands[sys.argv[1]]()
