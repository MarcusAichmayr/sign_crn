.PHONY: install test doc doc-pdf

install:
	sage -pip install --upgrade .

test:
	PYTHONPATH=. sage -t sign_crn/

doc:
	cd docs && make html

doc-pdf:
	cd docs && make latexpdf
