PKGNAME := $(shell sed -n "s/Package: *\([^ ]*\)/\1/p" DESCRIPTION)
PKGVERS := $(shell sed -n "s/Version: *\([^ ]*\)/\1/p" DESCRIPTION)
PKGSRC  := $(shell basename `pwd`)

all: rd check clean

alldocs: rd readme mkdocs

rd:
	Rscript -e 'roxygen2::roxygenise(".")'

readme:
	Rscript -e 'rmarkdown::render("README.Rmd")'

readme2:
	Rscript -e 'rmarkdown::render("README.Rmd", "html_document")'

build:
	#cd ..;\
	#R CMD build $(PKGSRC)
	Rscript -e 'devtools::build()'
	
build2:
	cd ..;\
	R CMD build --no-build-vignettes $(PKGSRC)

install:
	cd ..;\
	R CMD INSTALL $(PKGNAME)_$(PKGVERS).tar.gz

check: 
	#cd ..;\
	#Rscript -e 'rcmdcheck::rcmdcheck("$(PKGNAME)_$(PKGVERS).tar.gz")'
	# document = FALSE on purpose: devtools::check() regenerates every Rd file
	# by default, which silently rewrites man/ on every check and leaves the
	# tree dirty (it also reorders NAMESPACE and can drop exports). Documentation
	# regeneration is `make rd`, and `make all` already runs rd before check.
	Rscript -e 'devtools::check(document = FALSE)'

# Inner loop. `make check` is the OUTER loop only (milestone / pre-commit).
# Usage: make test FILES="tests/testthat/test-a.R tests/testthat/test-b.R"
#        make test-grep PAT="ai-evidence|ai-claims"
#        make check-tests
# All three keep load_all() OUTSIDE the loop so each file pays import only once.
# Filter by area (PAT); do not add SLOW_TESTS gates — see AGENTS.md.
test:
	Rscript -e 'suppressMessages(devtools::load_all(".", quiet=TRUE)); for (f in strsplit(Sys.getenv("FILES"), " +")[[1]]) testthat::test_file(f, reporter="summary")'

test-grep:
	Rscript -e 'suppressMessages(devtools::load_all(".", quiet=TRUE)); testthat::test_dir("tests/testthat", filter=Sys.getenv("PAT"), reporter="summary", stop_on_failure=FALSE)'

check-tests:
	Rscript -e 'NOT_CRAN=true devtools::test()'

# The release gate (CI is manual-only; this is the one that counts): clean tree,
# roxygen in sync, make check 0/0/0, install, full book render. See the script.
release-check:
	bash .dev/release-check.sh

check2: build
	cd ..;\
	R CMD check $(PKGNAME)_$(PKGVERS).tar.gz

bioccheck:
	cd ..;\
	Rscript -e 'BiocCheck::BiocCheck("$(PKGNAME)_$(PKGVERS).tar.gz")'

clean:
	cd ..;\
	$(RM) -r $(PKGNAME).Rcheck/
