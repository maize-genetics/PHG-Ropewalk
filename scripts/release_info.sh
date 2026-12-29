#!/bin/sh
# Release metadata, used by .github/workflows/release.yml and ci.yml (procedure: RELEASES.md, "Making a release").
# Run from the repository root.
#   sh scripts/release_info.sh version         print PRW_VERSION from rb3priv.h (the one place it is defined)
#   sh scripts/release_info.sh notes VERSION   print the body of RELEASES.md's "## PHG-Ropewalk VERSION (...)" entry
#   sh scripts/release_info.sh check           PRW_VERSION, RELEASES.md's top entry and the README agree
# Exits non-zero with a message on stderr when something cannot be read or does not agree.
set -eu

HDR=${RELEASE_HDR:-rb3priv.h}
NOTES=${RELEASE_NOTES:-RELEASES.md}
README=${RELEASE_README:-README.md}

die() { echo "release_info.sh: $*" >&2; exit 1; }

version() {
	[ -r "$HDR" ] || die "cannot read $HDR"
	n=$(grep -c '^#define PRW_VERSION ' "$HDR" || true)
	[ "$n" = 1 ] || die "expected exactly one '#define PRW_VERSION' line in $HDR, found $n"
	v=$(sed -n 's/^#define PRW_VERSION "\([0-9][0-9A-Za-z.+-]*\)"[[:space:]]*\(\/\*.*\)\{0,1\}$/\1/p' "$HDR")
	[ -n "$v" ] || die "cannot parse PRW_VERSION in $HDR (want: #define PRW_VERSION \"<digits, letters, . + ->\")"
	echo "$v"
}

# body of the entry: the lines after its heading, up to the next "## " heading, blank lines at both ends removed
notes() {
	[ -r "$NOTES" ] || die "cannot read $NOTES"
	awk -v want="## PHG-Ropewalk $1 (" '
		index($0, want) == 1 { found = 1; inside = 1; next }
		inside && /^## / { inside = 0 }
		inside { line[++n] = $0 }
		END {
			if (!found) exit 2
			s = 1; while (s <= n && line[s] ~ /^[[:space:]]*$/) ++s
			e = n; while (e >= s && line[e] ~ /^[[:space:]]*$/) --e
			for (i = s; i <= e; ++i) print line[i]
			if (e < s) exit 3
		}' "$NOTES" || {
		rc=$?
		[ "$rc" = 2 ] && die "$NOTES has no '## PHG-Ropewalk $1 (<date>)' entry: add the release notes before releasing"
		[ "$rc" = 3 ] && die "$NOTES: the '## PHG-Ropewalk $1' entry is empty"
		die "cannot read the notes entry from $NOTES"
	}
}

check() {
	v=$(version)
	top=$(sed -n 's/^## PHG-Ropewalk \([^ ]*\) (.*/\1/p' "$NOTES" | head -n 1)
	[ -n "$top" ] || die "$NOTES has no '## PHG-Ropewalk <version> (<date>)' entry"
	rv=$(grep -o 'The current release is PHG-Ropewalk [^ ]*' "$README" | head -n 1 | sed 's/.* //; s/[.,;:]$//')
	[ -n "$rv" ] || die "$README has no 'The current release is PHG-Ropewalk <version>' sentence"
	bad=0
	[ "$top" = "$v" ] || { echo "release_info.sh: $HDR PRW_VERSION is $v but the top entry of $NOTES is $top" >&2; bad=1; }
	[ "$rv" = "$v" ] || { echo "release_info.sh: $HDR PRW_VERSION is $v but $README says $rv" >&2; bad=1; }
	[ "$bad" = 0 ] || exit 1
	notes "$v" > /dev/null
	echo "PRW_VERSION $v = top entry of $NOTES = $README; tag phg-ropewalk-$v"
}

case "${1:-}" in
	version) version ;;
	notes) [ $# -eq 2 ] || die "usage: $0 notes VERSION"; notes "$2" ;;
	check) check ;;
	*) die "usage: $0 version | notes VERSION | check" ;;
esac
