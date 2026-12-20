#!/usr/bin/env bash
# Resolve one library's SRA accession from metadata.
#
# The sample-group metadata field `accession` is either a single accession
# (one library) or a comma-separated list aligned positionally with
# config.library_ids. Every library must have its own distinct accession:
# reusing one accession for multiple libraries would download and align the
# same reads twice under different library IDs, so duplicates are rejected.
#
# config.library_ids may be a comma-separated scalar ("u1,u2") or a TOML
# array (["u1","u2"], which the engine renders as "u1 u2"); both comma and
# whitespace separators are accepted for both lists.
#
# Usage: select_library_accession.sh <library_ids> <accessions> <library>
# Prints the selected accession on stdout; exits non-zero on any mismatch.
set -euo pipefail

if [ "$#" -ne 3 ]; then
    echo "usage: $0 <library_ids> <accessions> <library>" >&2
    exit 2
fi

LIBRARY_IDS="$1"
ACCESSIONS="$2"
TARGET="$3"

trim() {
    local value="$1"
    value="${value#"${value%%[![:space:]]*}"}"
    value="${value%"${value##*[![:space:]]}"}"
    printf '%s' "$value"
}

# Split on commas and/or whitespace, stripping TOML-array punctuation; the
# result is placed in SPLIT_TOKENS (bash 3.2 compatible, no globbing).
SPLIT_TOKENS=()
split_tokens() {
    local value raw=() token
    value=$(printf '%s' "$1" | tr -d '[]"' | tr ',' ' ')
    IFS=$' \t\n' read -r -a raw <<< "$value" || true
    SPLIT_TOKENS=()
    for token in "${raw[@]}"; do
        if [ -n "$token" ]; then
            SPLIT_TOKENS+=("$token")
        fi
    done
}

LIBRARY_IDS_TRIMMED=$(trim "$LIBRARY_IDS")
ACCESSIONS_TRIMMED=$(trim "$ACCESSIONS")
if [ -z "$LIBRARY_IDS_TRIMMED" ]; then
    echo "ERROR: config.library_ids is empty" >&2
    exit 1
fi
if [ -z "$ACCESSIONS_TRIMMED" ]; then
    echo "ERROR: accession metadata is empty; provide one accession per library (comma-separated, aligned with library_ids)." >&2
    exit 1
fi

split_tokens "$LIBRARY_IDS_TRIMMED"
LIBS=("${SPLIT_TOKENS[@]}")
split_tokens "$ACCESSIONS_TRIMMED"
ACCS=("${SPLIT_TOKENS[@]}")

if [ "${#LIBS[@]}" -eq 0 ]; then
    echo "ERROR: config.library_ids is empty" >&2
    exit 1
fi
if [ "${#ACCS[@]}" -ne "${#LIBS[@]}" ]; then
    echo "ERROR: library_ids has ${#LIBS[@]} entries but accession metadata has ${#ACCS[@]}; provide one accession per library (comma-separated, aligned with library_ids)." >&2
    exit 1
fi

for i in "${!ACCS[@]}"; do
    for j in "${!ACCS[@]}"; do
        if [ "$i" -lt "$j" ] && [ "${ACCS[$i]}" = "${ACCS[$j]}" ]; then
            echo "ERROR: duplicate accession '${ACCS[$i]}' in metadata '$ACCESSIONS'; every library must carry a distinct accession." >&2
            exit 1
        fi
    done
done

for idx in "${!LIBS[@]}"; do
    if [ "${LIBS[$idx]}" = "$TARGET" ]; then
        accession="${ACCS[$idx]}"
        if [ -z "$accession" ]; then
            echo "ERROR: no accession for library '$TARGET' in metadata '$ACCESSIONS'" >&2
            exit 1
        fi
        printf '%s\n' "$accession"
        exit 0
    fi
done

echo "ERROR: library '$TARGET' is not listed in config.library_ids '$LIBRARY_IDS'" >&2
exit 1
