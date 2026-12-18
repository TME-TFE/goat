# Regenerates goat_tooltips.py of the GOAT options editor from the switch
# documentation (Documentation/switches.tex of the bugfix-main branch) and
# the sources of GOAT, e.g.
#
#   make SWITCHES=/path/to/goat-bugfix-main/Documentation/switches.tex

SWITCHES ?= ../Documentation/switches.tex
SRC ?= ../src

goat_tooltips.py : $(SWITCHES) create_goat_tooltips.py goat_source_switches.py
	python3 create_goat_tooltips.py $(SWITCHES) $(SRC) > $@
