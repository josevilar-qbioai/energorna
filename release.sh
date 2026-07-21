#!/usr/bin/env bash
#
# release.sh — publish a version of energorna in one command.
#
#   ./release.sh 0.1.0            # bump + test + build + check + upload to PyPI
#   ./release.sh 0.1.0 --test     # same, but upload to TestPyPI (rehearsal)
#   ./release.sh 0.1.0 --dry      # bump + test + build + check, WITHOUT uploading
#
# Requirements: python3, and `pip install build twine`. Tokens in ~/.pypirc
# (use pypirc.template). Requires 2FA on the PyPI/TestPyPI account.
# Or just: git tag v0.1.0 && git push --tags  → the publish.yml workflow (OIDC).
#
set -euo pipefail

NEW="${1:-}"
MODE="${2:-}"
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"

if [ -z "$NEW" ]; then
  echo "usage: ./release.sh X.Y.Z [--test | --dry]"; exit 1
fi
if ! echo "$NEW" | grep -Eq '^[0-9]+\.[0-9]+\.[0-9]+$'; then
  echo "✗ invalid version (expected semver X.Y.Z): $NEW"; exit 1
fi

# 0) Preflight: required tools in this interpreter
missing=""
for mod in build twine pytest; do
  python3 -c "import $mod" 2>/dev/null || missing="$missing $mod"
done
if [ -n "$missing" ]; then
  echo "✗ Missing tools in $(python3 -c 'import sys;print(sys.executable)'):$missing"
  echo "  Install with:  pip install$missing"
  exit 1
fi

echo "▶ Preparing release $NEW …"

# 1) Version bump (single-source: pyproject + __init__)
python3 - "$NEW" <<'PY'
import re, sys
v = sys.argv[1]
for path, pat in [("pyproject.toml", r'(?m)^version = ".*"'),
                  ("energorna/__init__.py", r'(?m)^__version__ = ".*"')]:
    s = open(path).read()
    repl = 'version = "%s"' % v if path.endswith("toml") else '__version__ = "%s"' % v
    s2, n = re.subn(pat, repl, s, count=1)
    assert n == 1, "version line not found in " + path
    open(path, "w").write(s2)
print("  · version set to", v, "in pyproject.toml and __init__.py")
PY

# 2) CHANGELOG reminder (non-blocking)
grep -q "\[$NEW\]" CHANGELOG.md 2>/dev/null || \
  echo "  ⚠ remember to add the [$NEW] entry in CHANGELOG.md"

# 3) Tests
echo "▶ Tests…"
python3 -m pytest tests/ -q

# 4) Clean build
echo "▶ Build…"
rm -rf dist build ./*.egg-info
python3 -m build >/dev/null
python3 -m twine check dist/*

# 5) Upload (by mode)
case "$MODE" in
  --dry)
    echo "✓ Artifacts in dist/ (--dry mode, no upload). Contents:"; ls -1 dist/ ;;
  --test)
    echo "▶ Uploading to TestPyPI…"
    python3 -m twine upload -r testpypi dist/*
    echo "✓ On TestPyPI. Try: pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple energorna==$NEW" ;;
  "")
    echo "▶ Uploading to PyPI (real)…"
    python3 -m twine upload dist/*
    echo "✓ Published. pip install energorna==$NEW"
    echo "  Remember: git commit -am 'release $NEW' && git tag v$NEW && git push --tags" ;;
  *)
    echo "✗ unknown mode: $MODE (use --test or --dry)"; exit 1 ;;
esac
