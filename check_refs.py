"""Check the section references of the Markdown files in this archive.

The files at the top level, in notes/ and in the directories of notes/ are cited by their name alone, other files by their path.

A reference is "§N" or "§N.M"; lists such as "§1–§5, §8 and §9" count each number.  A reference preceded by a file
name ending in .md must match a heading "## N. ..." or "### N.M ..." of that file.  A reference without a file name
must match a heading of the file it stands in or, if that file has no numbered headings, of the Markdown file named
most recently before it.  Exits nonzero if a reference does not resolve.

The notes are also checked against their order of dependence: a note listed in UPSTREAM must not cite, by section, any
of the notes that build on it.  Naming such a note without a section number, as a pointer to where a subject
continues, is allowed.  Usage: uv run --locked python check_refs.py
"""
import pathlib, re, sys

root = pathlib.Path(__file__).parent
flat = {root, root / "notes"} | {p for p in (root / "notes").iterdir() if p.is_dir()}   # files of these directories are cited by their name alone
files = sorted(p for p in root.rglob("*.md"))
heads = {}
for p in files:
    text = p.read_text(encoding="utf-8")
    heads[p.name if p.parent in flat else str(p.relative_to(root))] = set(re.findall(r"^#{2,3} (\d+(?:\.\d+)?)[. ]", text, re.M))
name = r"`?([A-Za-z0-9_./-]+\.md)`?"
ref = re.compile(r"(?:" + name + r"[^§`\n]{0,3})?§(\d+(?:\.\d+)?)((?:(?:, | and |–|, and | to | or )§\d+(?:\.\d+)?)*)")
UPSTREAM = {                                                                       # note: notes that build on it
    "area-covariance-kernel.md": ["occupancy-covariance-kernel.md", "kernel-diagonal.md", "configuration-variations.md", "configuration-theory.md", "two-ring-family.md", "closure.md", "classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "occupancy-covariance-kernel.md": ["kernel-diagonal.md", "configuration-variations.md", "configuration-theory.md", "two-ring-family.md", "closure.md", "classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "kernel-diagonal.md": ["configuration-variations.md", "configuration-theory.md", "two-ring-family.md", "closure.md", "classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "configuration-variations.md": ["mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "configuration-theory.md": ["two-ring-family.md", "closure.md", "classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "two-ring-family.md": ["closure.md", "classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "closure.md": ["classification.md", "mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "classification.md": ["mode-bounds.md", "mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "mode-bounds.md": ["mercator-limit.md", "mercator-limit-validation.md", "first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "two-cap-projection.md", "three-band-exterior.md", "four-band-exclusion.md", "minimizers-at-23-25.md"],
    "mercator-limit.md": ["first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "minimizers-at-23-25.md"],
    "mercator-limit-validation.md": ["first-attainment.md", "equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "minimizers-at-23-25.md"],
    "first-attainment.md": ["equatorial-pair-family.md", "pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "minimizers-at-23-25.md"],
    "equatorial-pair-family.md": ["pole-triangle-family.md", "local-minima-survey.md", "fleet-optimum.md", "identification.md", "minimizers-at-23-25.md"],
    "pole-triangle-family.md": ["local-minima-survey.md", "fleet-optimum.md", "identification.md", "minimizers-at-23-25.md"],
    "identification.md": ["minimizers-at-23-25.md", "fleet-optimum.md"],
    "two-cap-projection.md": ["minimizers-at-23-25.md"],
    "three-band-exterior.md": ["minimizers-at-23-25.md"],
    "four-band-exclusion.md": ["minimizers-at-23-25.md"],
    "minimizers-at-23-25.md": ["fleet-optimum.md"],
}
bad = total = against = 0
for p in files:
    here = p.name if p.parent in flat else str(p.relative_to(root)); text = p.read_text(encoding="utf-8"); offset = 0
    for n, line in enumerate(text.split("\n"), 1):
        for m in ref.finditer(line):
            target = m.group(1)
            if target is None:
                target = here
                if not heads[here]:                                              # no numbered headings: the file named most recently
                    named = re.findall(name, text[:offset + m.start()]); target = named[-1] if named else here
            if target not in heads: target = pathlib.Path(target).name
            if target in UPSTREAM.get(here, ()):
                against += 1; print(f"{here}:{n}: cites {target} §{m.group(2)}, a note that builds on it")
            for sec in [m.group(2)] + re.findall(r"§(\d+(?:\.\d+)?)", m.group(3)):
                total += 1
                if target not in heads or sec not in heads[target]:
                    bad += 1; print(f"{here}:{n}: §{sec} does not resolve in {target}")
        offset += len(line) + 1
print(f"{total} section references in {len(files)} files; {bad} unresolved; {against} against the order of dependence")
sys.exit(1 if bad or against else 0)
