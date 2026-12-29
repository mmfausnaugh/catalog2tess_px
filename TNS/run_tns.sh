#!/usr/bin/env bash
# Runs the two TNS scripts.  tns.plist makes a Mac do this every Tuesday and Friday.
#
# To install, from the TNS directory and in your usual python environment:
#   mkdir -p ~/Library/LaunchAgents
#   sed "s|TNSDIR|$PWD|; s|PYTHON|$(which python)|" tns.plist > ~/Library/LaunchAgents/tns.plist
#   launchctl bootstrap gui/$(id -u) ~/Library/LaunchAgents/tns.plist
# To run it now:    launchctl kickstart gui/$(id -u)/tns
# To turn it off:   launchctl bootout gui/$(id -u)/tns; rm ~/Library/LaunchAgents/tns.plist
# The log is /tmp/tns.log

python="$1"      #path to python, set in tns.plist
cd "$(dirname "$0")"
echo "=== started $(date)"

"$python" TNS_check_classification.py > reclass_list
#./remove_objects.sh      #uncomment to drop reclassified objects, so the scraper adds them back updated
"$python" -u TNS_scraper.py | grep -v api_key      #keeps the API key out of the log

echo "=== finished $(date)"
