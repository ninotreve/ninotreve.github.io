PYTHON ?= python3

.PHONY: cv check-cv test serve build

cv:
	$(PYTHON) script/build-cv.py

check-cv:
	$(PYTHON) script/build-cv.py --check

test:
	$(PYTHON) -m unittest discover -s tests

serve: cv
	bundle exec jekyll serve

build: cv
	bundle exec jekyll build
