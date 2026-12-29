You probably need to install xcode command line utilities first:
xcode-select --install

(Or, if you know what you are doing, set up a C compiler with homebrew)

To install, clone the git repo, and run
`bash compile_fpg.sh`

Then install the Python packages (`requirements.txt` lists the versions that were checked):
`python3 -m pip install -r requirements.txt`

