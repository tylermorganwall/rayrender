#!/bin/sh
# From the repository root. Only the isolated copy gains a diagnostic entry point.
set -eu
work=${1:?supply a fresh build directory outside the checkout}
mkdir -p "$work/srcpkg" "$work/lib"
for file in DESCRIPTION NAMESPACE R src inst man configure configure.win cleanup; do
  rsync -a --exclude='*.o' --exclude='*.so' "$file" "$work/srcpkg/"
done
mkdir -p "$work/srcpkg/tools"
rsync -a tools/config.R tools/config "$work/srcpkg/tools/"
python3 - "$work/srcpkg" <<'PY'
import sys
from pathlib import Path
src = Path(sys.argv[1]) / "src"
header = src / "core/camera.h"
s = header.read_text()
needle = "  friend class GhostOptics;"
assert s.count(needle) == 1
header.write_text(s.replace(needle, needle + "\n  friend struct OpticsAudit;"))
ghost = src / "core/ghost_optics.cpp"
s = ghost.read_text()
s = s.replace('namespace {', 'thread_local std::vector<int>* audit_visits = nullptr;\nnamespace {', 1)
s = s.replace('const auto &s = surfaces[i];','const auto &s = surfaces[i];\n    if (audit_visits) audit_visits->push_back(i+1);')
s = s.replace('if (bounce) {','if (bounce) {\n      if (audit_visits) audit_visits->back() *= -1;')
ghost.write_text(s)
with (src / "polynomial_lens_rcpp.cpp").open("a") as out:
    out.write("\n" + Path("tools/optics-audit/primary.inc").read_text())
PY
Rscript --vanilla -e 'Rcpp::compileAttributes(commandArgs(TRUE)[1])' "$work/srcpkg"
R CMD INSTALL --no-byte-compile --library="$work/lib" "$work/srcpkg"
