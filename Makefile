.PHONY: all data figures pdf clean slides video

all: data figures pdf

data:
	cd code && python3 experiments.py

figures:
	cd code && python3 make_figures.py

pdf:
	cd report && xelatex -interaction=nonstopmode main.tex && xelatex -interaction=nonstopmode main.tex

slides:
	cd video && python3 make_slides.py

clean:
	rm -rf code/__pycache__ report/*.aux report/*.log report/*.out report/*.toc
