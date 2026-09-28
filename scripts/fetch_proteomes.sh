#!/usr/bin/env bash
# Fetch UniProt proteomes for the pool. Resolve first, download second.
#
#   bash scripts/fetch_proteomes.sh <outdir>              # resolve only, no download
#   bash scripts/fetch_proteomes.sh <outdir> --go         # resolve, then download
#   bash scripts/fetch_proteomes.sh <outdir> --go "Phytophthora capsici" ...
#
#   EH_DEBUG=1 bash scripts/fetch_proteomes.sh <outdir>   # print URLs and raw replies
#
# Species are resolved by NCBI TAXONOMY ID (falling back to organism name for
# species outside the built-in map) rather than by hardcoded UPxxxxxxxxx
# accessions, because accessions get superseded when a genome is re-annotated
# and a stale one fails silently by returning an empty FASTA.
#
# DIAGNOSTICS ARE NOT SUPPRESSED. An earlier version sent curl's stderr to
# /dev/null and reported every species as "NO REFERENCE PROTEOME", which is
# indistinguishable from a proxy block, a DNS failure, a TLS error and a changed
# query syntax. If a lookup fails now, the HTTP status and the first line of the
# reply are printed, because "the network is blocked" and "this species has no
# reference proteome" need completely different responses from you.
#
# The query asks for ALL proteomes of a species and picks the one with the MOST
# proteins (proteome_type is no longer a returnable field). Largest is not always
# best - an assembly with uncollapsed haplotypes is inflated and wins this sort -
# so the chosen UPID is printed and recorded in fetch_manifest.tsv; check it. Several
# oomycete genomes are annotated but NOT flagged as reference proteomes; a
# server-side filter silently drops those, which for this genus is most of them.
#
# WHICH SPECIES, AND WHICH TO KEEP OUT ------------------------------------
#
# The default list is Phytophthora ONLY, and that is a benchmark decision:
#
#   The 212 curated positives are 129 HaRxL (Hyaloperonospora arabidopsidis)
#   and 83 PvRXLR (Plasmopara viticola). Putting either proteome in the TRAINING
#   pool destroys the benchmark. make_pool.sh filters the pool against the truth
#   set at 98% identity, which removes the benchmark sequences themselves - but
#   NOT their 80-95% identical paralogues, and a profile trained on a
#   92%-identical paralogue finds the curated positive trivially. The measured
#   recall would be memorisation wearing a cross-genus disguise.
#
#   Add H. arabidopsidis or Pl. viticola only if you are also prepared to retire
#   this benchmark and curate a new one.
#
# Downloads land in <outdir> as <Genus_species>.faa, ready for make_pool.sh.
set -uo pipefail

OUT="${1:?output directory, e.g. ~/proteomes}"
shift || true
GO=0
if [ "${1:-}" = "--go" ]; then GO=1; shift; fi

SPECIES=("$@")
if [ "${#SPECIES[@]}" -eq 0 ]; then
    SPECIES=("Phytophthora infestans" "Phytophthora capsici"
             "Phytophthora parasitica" "Phytophthora cinnamomi"
             "Phytophthora palmivora" "Phytophthora kernoviae"
             "Phytophthora fragariae" "Phytophthora rubi")
fi

# NCBI taxonomy IDs for the 8 default species — bypasses text-search field names.
declare -A TAXIDS=(
    ["Phytophthora infestans"]="403677"  # T30-4 strain; UP001163573 not in UniProtKB
    ["Phytophthora capsici"]="70637"
    ["Phytophthora parasitica"]="4788"
    ["Phytophthora cinnamomi"]="4784"
    ["Phytophthora palmivora"]="4796"
    ["Phytophthora kernoviae"]="257781"
    ["Phytophthora fragariae"]="44272"
    ["Phytophthora rubi"]="92402"
)

# NCBI taxonomy IDs for the 8 default species — bypasses text-search field names.
declare -A TAXIDS=(
    ["Phytophthora infestans"]="403677"  # T30-4 strain; UP001163573 not in UniProtKB
    ["Phytophthora capsici"]="70637"
    ["Phytophthora parasitica"]="4788"
    ["Phytophthora cinnamomi"]="4784"
    ["Phytophthora palmivora"]="4796"
    ["Phytophthora kernoviae"]="257781"
    ["Phytophthora fragariae"]="44272"
    ["Phytophthora rubi"]="92402"
)

# NCBI taxonomy IDs for the 8 default species.
# The proteomes/stream endpoint no longer accepts organism name queries;
# taxonomy_id is the stable alternative.
declare -A TAXIDS=(
    ["Phytophthora infestans"]="403677"  # T30-4 strain; UP001163573 not in UniProtKB
    ["Phytophthora capsici"]="70637"
    ["Phytophthora parasitica"]="4788"
    ["Phytophthora cinnamomi"]="4784"
    ["Phytophthora palmivora"]="4796"
    ["Phytophthora kernoviae"]="257781"
    ["Phytophthora fragariae"]="44272"
    ["Phytophthora rubi"]="92402"
)

command -v curl >/dev/null || { echo "curl not found" >&2; exit 1; }
mkdir -p "$OUT"
API="${EH_API:-https://rest.uniprot.org}"
DEBUG="${EH_DEBUG:-0}"

urlenc() { python3 -c 'import sys,urllib.parse;print(urllib.parse.quote(sys.argv[1]))' "$1"; }

# api_get <url> ECHOES the HTTP status; the body lands in $API_BODY and curl's
# own message in $API_ERRF. It does NOT print the body on stdout, because
# callers use $( ) and a function's variable assignments do not survive a
# command substitution - an earlier version set $API_STATUS inside one and the
# caller always saw it empty, which rendered every failure as "?" and made a
# blocked proxy look like a missing species. Never hide a failure, and never
# report one through a variable that cannot cross the subshell boundary.
API_BODY="$(mktemp)"; API_ERRF="$(mktemp)"
trap 'rm -f "$API_BODY" "$API_ERRF"' EXIT
api_get() {
    local url="$1" st
    [ "$DEBUG" = "1" ] && echo "    GET $url" >&2
    st=$(curl -sS --max-time 90 --retry 2 --retry-delay 3 \
              -w '%{http_code}' -o "$API_BODY" "$url" 2>"$API_ERRF") || st="000"
    echo "${st:-000}"
}
api_err() { head -1 "$API_ERRF" 2>/dev/null; }

# --- connectivity check, once, before blaming the species -----------------
echo "=== checking $API ==="
st="$(api_get "$API/proteomes/UP000006643?format=tsv&fields=upid,organism")"
if [ "$st" != "200" ]; then
    echo "  UNREACHABLE (HTTP $st)" >&2
    [ -n "$(api_err)" ] && echo "  curl: $(api_err)" >&2
    echo >&2
    echo "  This is a network problem, not a species problem. Nothing was looked up." >&2
    echo "  Re-run with EH_DEBUG=1 to see the URL that failed."
    echo "  If this machine needs a proxy, export https_proxy before re-running;" >&2
    echo "  otherwise download the proteomes on a machine that has access and" >&2
    echo "  copy the .faa files into $OUT - make_pool.sh does not care where" >&2
    echo "  they came from." >&2
    exit 1
fi
echo "  reachable (probe: $(awk -F'\t' 'NR==2{print $1, $2}' "$API_BODY"))"
echo

echo "=== resolving ==="
printf '  %-30s %-14s %10s\n' SPECIES UPID PROTEINS
declare -a PLAN=()
for sp in "${SPECIES[@]}"; do
    slug="$(echo "$sp" | tr ' ' '_')"
    if [ -s "$OUT/$slug.faa" ]; then
        printf '  %-30s %-14s %10s  %s\n' "$sp" "-" \
               "$(grep -c '^>' "$OUT/$slug.faa")" "already present, skipping"
        continue
    fi
        tid="${TAXIDS[$sp]:-}"
    if [ -n "$tid" ]; then
        q=$(urlenc "taxonomy_id:$tid")
    else
        tid="${TAXIDS[$sp]:-}"
    if [ -n "$tid" ]; then
        q=$(urlenc "taxonomy_id:$tid")
    else
        q=$(urlenc "organism:\"$sp\"")
    fi
    fi
    st="$(api_get "$API/proteomes/stream?query=${q}&format=tsv&fields=upid,organism,protein_count")"
    if [ "$st" != "200" ]; then
        printf '  %-30s %-14s %10s  %s\n' "$sp" "-" "-" "HTTP $st"
        [ -n "$(api_err)" ] && echo "      curl: $(api_err)" >&2
        echo "      $(head -1 "$API_BODY")" >&2
        continue
    fi
    body="$(cat "$API_BODY")"
    # Prefer a Reference proteome, else the one with the most proteins.
    row="$(echo "$body" | awk -F'\t' 'NR>1 && $4 ~ /Reference/' | sort -t$'\t' -k3,3nr | head -1)"
    [ -z "$row" ] && row="$(echo "$body" | awk -F'\t' 'NR>1' | sort -t$'\t' -k3,3nr | head -1)"
    if [ -z "$row" ]; then
        printf '  %-30s %-14s %10s  %s\n' "$sp" "-" "-" "no proteome in UniProt"
        continue
    fi
    upid=$(echo "$row" | cut -f1); n=$(echo "$row" | cut -f3)
    printf '  %-30s %-14s %10s\n' "$sp" "$upid" "$n"
    PLAN+=("$upid=$slug")
done

echo
if [ "${#PLAN[@]}" -eq 0 ]; then
    echo "  nothing to download."
    echo "  If every row above says 'no proteome in UniProt', re-run with"
    echo "  EH_DEBUG=1 and paste one of the printed URLs into a browser - that"
    echo "  distinguishes a changed query syntax from a genuinely absent genome."
    exit 0
fi
if [ "$GO" -ne 1 ]; then
    echo "  ${#PLAN[@]} proteome(s) to fetch. Re-run with --go to download them."
    echo "  Nothing was written."
    exit 0
fi

echo "=== downloading ==="
for item in "${PLAN[@]}"; do
    upid="${item%%=*}"; slug="${item#*=}"
    q=$(urlenc "proteome:$upid")
    tmp="$OUT/.$slug.part"
    [ "$DEBUG" = "1" ] && echo "    GET $API/uniprotkb/stream?query=${q}&format=fasta" >&2
    if ! curl -sS --max-time 1800 --retry 3 --retry-delay 5 \
              "$API/uniprotkb/stream?query=${q}&format=fasta&includeIsoform=false" \
              -o "$tmp"; then
        echo "  $slug: download FAILED" >&2; rm -f "$tmp"; continue
    fi
    n=$(grep -c '^>' "$tmp" 2>/dev/null) || n=0; n="${n:-0}"
    # A silent empty or truncated response is the failure that matters: an empty
    # .faa in the pool directory looks like a species with no proteins rather
    # than like a failed download.
    if [ "${n:-0}" -lt 100 ]; then
        echo "  $slug: only $n sequences returned - treating as a failed fetch" >&2
        echo "         check $API/proteomes/$upid" >&2
        rm -f "$tmp"; continue
    fi
    mv "$tmp" "$OUT/$slug.faa"
    printf '  %-30s %8s sequences  -> %s\n' "$slug" "$n" "$OUT/$slug.faa"
    # provenance: UniProt releases change, so record exactly what was fetched
    [ -s "$OUT/fetch_manifest.tsv" ] || \
        printf 'slug\tupid\tsequences\tfetched_utc\tsha256\n' > "$OUT/fetch_manifest.tsv"
    printf '%s\t%s\t%s\t%s\t%s\n' "$slug" "$upid" "$n" \
        "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$(sha256sum "$OUT/$slug.faa" | cut -d' ' -f1)" \
        >> "$OUT/fetch_manifest.tsv"
done

echo
echo "=== next ==="
echo "  Assemble the pool (the truth file is REQUIRED - see make_pool.sh):"
echo
echo "    bash scripts/make_pool.sh data/pool/pool_multi.faa \\"
echo "        <the 212-positive truth FASTA: HaRxL + PvRXLR> \\"
echo "        Psoj=~/proteomes/Psojae_P6497_v3.faa \\"
echo "        Pram=~/proteomes/Pram_NA1_principal.faa \\"
for item in "${PLAN[@]}"; do
    slug="${item#*=}"
    tag=$(echo "$slug" | awk -F_ '{printf "%s%s", toupper(substr($1,1,1)), substr($2,1,3)}')
    [ -s "$OUT/$slug.faa" ] && echo "        $tag=$OUT/$slug.faa \\"
done
echo ""
echo "  make_pool.sh does NOT rewrite identifiers, so the seed file's IDs stay"
echo "  valid against the Psoj/Pram entries. If two proteomes share an id with"
echo "  different sequences it stops and names them rather than renaming."
