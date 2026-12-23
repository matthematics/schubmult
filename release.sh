#!/usr/bin/env bash
# Tag main with a release version and, after confirmation, push the tag.
# Pushing a bare-version tag triggers the wheels (PyPI + GitHub Release) and docs workflows.
#
# Usage: ./release.sh <tag>      e.g. ./release.sh 6.0.0
set -euo pipefail

usage() {
    echo "Usage: $0 <tag>   (bare version, e.g. 6.0.0 or 6.1.0b1)" >&2
    exit 2
}

run() {
    echo "+ $*"
    "$@"
}

confirm() {
    local answer
    while true; do
        read -r -p "$1 [Y/N] " answer
        case "$answer" in
            [Yy]) return 0 ;;
            [Nn]) return 1 ;;
            *) echo "Please answer Y or N." ;;
        esac
    done
}

[[ $# -eq 1 ]] || usage
tag="$1"
[[ "$tag" =~ ^[0-9]+\.[0-9]+\.[0-9]+((a|b|rc)[0-9]+)?$ ]] || {
    echo "Error: '$tag' is not a bare release version." >&2
    usage
}

cd "$(git rev-parse --show-toplevel)"

if [[ -n "$(git status --porcelain --untracked-files=no)" ]]; then
    echo "Error: tracked files have uncommitted changes; commit or stash them first." >&2
    exit 1
fi
if git rev-parse -q --verify "refs/tags/$tag" >/dev/null; then
    echo "Error: tag $tag already exists locally." >&2
    exit 1
fi

run git checkout main
run git pull --ff-only origin main

if git ls-remote --exit-code --tags origin "refs/tags/$tag" >/dev/null; then
    echo "Error: tag $tag already exists on origin." >&2
    exit 1
fi

run git log -1 --oneline
if ! confirm "Tag this commit as $tag?"; then
    echo "Aborted; nothing was tagged."
    exit 1
fi

run git tag -a "$tag" -m "Release $tag"

if confirm "Push release $tag?"; then
    run git push origin "$tag"
else
    echo "Not pushed. Push later with: git push origin $tag"
    echo "Or delete the local tag with: git tag -d $tag"
fi
