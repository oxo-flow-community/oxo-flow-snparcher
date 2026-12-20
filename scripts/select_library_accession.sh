#!/usr/bin/env bash
# Resolve one library's SRA accession from metadata.
#
# The sample-group metadata field `accession` is either a single accession
# (one library) or a comma-separated list aligned positionally with
# config.library_ids. Every library must have its own accession: reusing one
# accession for multiple libraries would download and align the same reads
# twice under different library IDs.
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

IFS=',' read -r -a RAW_LIBS <<< "$LIBRARY_IDS_TRIMMED"
IFS=',' read -r -a RAW_ACCS <<< "$ACCESSIONS_TRIMMED"

LIBS=()
for entry in "${RAW_LIBS[@]}"; do
    entry=$(trim "$entry")
    if [ -n "$entry" ]; then
        LIBS+=("$entry")
    fi
done

ACCS=()
for entry in "${RAW_ACCS[@]}"; do
    entry=$(trim "$entry")
    if [ -n "$entry" ]; then
        ACCS+=("$entry")
    fi
done

if [ "${#LIBS[@]}" -eq 0 ]; then
    echo "ERROR: config.library_ids is empty" >&2
    exit 1
fi
if [ "${#ACCS[@]}" -ne "${#LIBS[@]}" ]; then
    echo "ERROR: library_ids has ${#LIBS[@]} entries but accession metadata has ${#ACCS[@]}; provide one accession per library (comma-separated, aligned with library_ids)." >&2
    exit 1
fi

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
