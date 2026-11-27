# The book is built HERE, not by CI. The full render executes ~110 chunks
# unconditionally and ~83 more behind switches, against real data and the Python
# environments in ~/.cache, and takes about 25 minutes on this machine; a hosted
# runner has neither the environments nor the cached data, and the book would
# have to be cut down to what it can run. Local is the only place the whole book
# runs, so local is the only place it is built and published:
#
#   make data      rebuild the cached objects (only when a data-raw script changed)
#   make gitbook   render to _book_full/ and write render-record.md
#   make publish   copy that render into docs/ (the gh-pages checkout) and commit
#                  there; it does NOT push. Then:  git -C docs push origin gh-pages
#
# That means the coverage the book provides for 69 exported functions is only as
# good as someone remembering to render -- so every render leaves a record
# (`render-record.md`) naming the sclet commit and how many chunks each chapter
# actually ran. Diff two records to see a chapter that quietly stopped executing.
.PHONY: gitbook gitbook-ai pdfbook epub clean cover record data publish

gitbook:
	SCLET_BOOKDOWN_EVAL=true R_BOOKDOWN_RENDER=1 \
	  Rscript -e 'library(bookdown); render_book("index.Rmd", "gitbook", output_dir = "_book_full")'
	$(MAKE) record

# The same render with the AI chapters executing. Five chunks in
# `ai-in-package` call a provider; the rest of the AI material runs on every
# render. This costs real credits and the prose changes with the model, which
# is why it is a separate target and not the default -- but it is the only way
# to check that the AI path still works end to end, so run it when the AI layer
# changes and diff `render-record.md` afterwards.
gitbook-ai:
	SCLET_BOOKDOWN_EVAL=true SCLET_BOOKDOWN_EVAL_AI=1 R_BOOKDOWN_RENDER=1 \
	  Rscript -e 'library(bookdown); render_book("index.Rmd", "gitbook", output_dir = "_book_full")'
	# The switch must reach `record` too: a recipe variable applies only to the
	# line that sets it, and record-render.R reads it to decide whether the AI
	# chunks RAN. Without this the record writes "AI chunks skipped / 0 ran"
	# for a render in which all eleven ran -- and the AI column is the one thing
	# this target exists to capture (measured 2026-10-27).
	SCLET_BOOKDOWN_EVAL=true SCLET_BOOKDOWN_EVAL_AI=1 $(MAKE) record

pdfbook:
	SCLET_BOOKDOWN_EVAL=true R_BOOKDOWN_RENDER=1 \
	  Rscript -e 'library(bookdown); render_book("index.Rmd", "pdf_book")'
	$(MAKE) record

epub:
	SCLET_BOOKDOWN_EVAL=true R_BOOKDOWN_RENDER=1 \
	  Rscript -e 'library(bookdown); render_book("index.Rmd", "epub_book")'

# Rebuild the cached objects the chapters read (velocity, CellRank, scVI, Visium,
# SCENIC reference files). Slow and Python-backed; run it when one of the
# data-raw scripts changes, not on every render.
data:
	cd data-raw && Rscript build-bookdown-data.R

# Copy the last full render into the gh-pages checkout (docs/) and commit it
# there. Deliberately stops before `git push`: publishing stays a manual act.
# It refuses to run unless the render is newer than every .Rmd, so a stale
# `_book_full/` cannot be published by accident, and it replaces docs/ wholesale
# (minus .git, .nojekyll, the knitr cache) so renamed chapters leave no orphans.
publish:
	Rscript publish-book.R _book_full docs

# What the last render executed. Cheap (reads the .Rmd sources; no knitting).
record:
	Rscript record-render.R . render-record.md

clean:
	Rscript -e 'bookdown::clean_book()';\
	rm -rf _book _bookdown_files _main.Rmd docs/sclet_cache

cover:
	Rscript -e 'source("book-cover.R")'
