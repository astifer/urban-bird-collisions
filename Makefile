PYTHON ?= python3
export PYTHONDONTWRITEBYTECODE := 1

.PHONY: paper check analysis reproduce

paper:
	"$(PYTHON)" paper/build.py

check:
	"$(PYTHON)" paper/verify.py

analysis:
	"$(PYTHON)" paper/run.py

reproduce: analysis
	"$(PYTHON)" paper/build.py
