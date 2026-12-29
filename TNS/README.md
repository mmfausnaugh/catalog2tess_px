# Updating the TNS lists

`update_tns.py` downloads the transients for every sector that is still
collecting them (from 5 days before the sector starts until 60 days after it
ends) and merges them into `sNN/sectorNN_camN_transients.txt`. New transients
are added, and known ones are refreshed, so new classifications come in too.
It needs `api_key.txt` in this directory.

    python update_tns.py --dry-run     # show which sectors would be updated
    python update_tns.py               # update them
    python update_tns.py 107 108       # update particular sectors

It searches as fast as the limits that TNS reports with each answer allow, or every
31 seconds if TNS does not report them. The log shows which.

## On a schedule (macOS)

    python schedule_tns.py install     # update every third day
    python schedule_tns.py status      # is it loaded, and the end of the log
    python schedule_tns.py uninstall

This uses launchd, which runs a job late if the Mac was asleep; cron skips it.
Run `install` with the python environment that normally runs these scripts, and
again if you move this directory or that environment. To update right now:

    launchctl kickstart gui/$(id -u)/catalog2tess.tns-update

(it does nothing if the last full update is less than 2.5 days old). A failed
update shows a notification and is tried again the next day. The log is
`~/Library/Logs/tns_update.log`. The job never commits or pushes.

Do not run `TNS_scraper.py` at the same time: both write the same files, and
share the TNS rate limit.

Sector dates come from `catalogs/catalog.py`, or from
`camera_pointings/planned_times.py` for sectors not in there yet. Those, and the
pointings, end at sector 134 (September 2028).
