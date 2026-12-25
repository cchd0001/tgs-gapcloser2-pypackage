.PHONY: all minimap2-build tgspaf install condainstall clean

PREFIX ?= /usr/local/TGS-GapCloser

all: minimap2-build
	$(MAKE) -C main_src_ont CC="$(CC)" CXX="$(CXX)"

minimap2-build:
	@test -f minimap2/Makefile || { echo 'Run git submodule update --init minimap2 first' >&2; exit 1; }
	$(MAKE) -C minimap2 CC="$(CC)"

tgspaf:
	$(MAKE) -C main_src_ont tgspaf CXX="$(CXX)"

install condainstall: all
	install -d "$(DESTDIR)$(PREFIX)/bin/refactor" "$(DESTDIR)$(PREFIX)/bin/tgsgapcloserbin"
	install -m 755 tgsgapcloser2 tgsgapcloser2-legacy minimap2/minimap2 "$(DESTDIR)$(PREFIX)/bin/"
	install -m 644 refactor/*.py "$(DESTDIR)$(PREFIX)/bin/refactor/"
	install -m 755 tgsgapcloserbin/tgsgapcloser tgsgapcloserbin/tgsgapcandidate tgsgapcloserbin/tgsseqsplit tgsgapcloserbin/tgsseqgen tgsgapcloserbin/tgspaf "$(DESTDIR)$(PREFIX)/bin/tgsgapcloserbin/"

clean:
	$(MAKE) -C main_src_ont clean
