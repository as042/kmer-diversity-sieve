#!/usr/bin/env bash
# e2e.sh -- end-to-end + backend-invariant tests for kmer-diversity-sieve.
#
# Builds all available backends and asserts the properties we care about on a
# deterministic synthetic fixture (no real data):
#   1. every backend runs and emits a non-empty promoted subset
#   2. the frequency filter FIRES on the single-process pass (>=1 removed)
#   3. serial is the DRIFT-FREE reference: its promoted set is stable run-to-run
#   4. threads(N) == mpi(N) BIT-FOR-BIT (identical promoted-header set) -- the
#      core cross-backend invariant, checked only when both are buildable
#   5. serial admit/reject counts are deterministic (golden regression)
#   6. --version prints the version and exits 0
#   7. --output writes one file equal to the per-rank files, concatenated
#   8. --no-month-partition collapses the same sequence across months
#   9. --dedup drops exact duplicates and promotes the same set
#  10. --emit-by-record keeps whole headers and emits a shared header once
#  11. a run of k A or T shared by unrelated sequences does not make them duplicates
#
# MPI is optional: if mpicc/mpirun are absent, the MPI lane is SKIPPED (not failed)
# so the suite still runs on a laptop with just a C compiler.
#
# Usage: tests/e2e.sh   (run from the repo root, or anywhere -- it cd's to repo root)
set -uo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
SRC="$ROOT/scripts/l1_pipeline.c"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# arch-appropriate tuning flag (clang on arm64 rejects -march=native)
case "$(uname -m)" in
  arm64|aarch64) ARCH="-mcpu=native" ;;
  *)             ARCH="-march=native" ;;
esac
# -Wno-misleading-indentation: the source is intentionally dense (multiple
# statements per line); the warning is pure style and not what these tests check.
CFLAGS="-O2 $ARCH -D_FILE_OFFSET_BITS=64 -Wall -Wno-misleading-indentation"

FAIL=0
ok()   { echo "  PASS: $*"; }
bad()  { echo "  FAIL: $*"; FAIL=1; }
skip() { echo "  SKIP: $*"; }

RUNOPTS="--min-len 200 --max-n-frac 0.5 --warmup 200"

echo "== generating deterministic fixture =="
python3 "$HERE/gen_fixture.py" 600 "$WORK/fixture.fasta"
FASTA="$WORK/fixture.fasta"

# --- build serial + threads (always) ---
echo "== building backends =="
cc $CFLAGS -o "$WORK/serial"  "$SRC" -lm            || { echo "serial build failed"; exit 1; }
cc $CFLAGS -pthread -DUSE_THREADS -o "$WORK/threads" "$SRC" -lm || { echo "threads build failed"; exit 1; }
HAVE_MPI=0
if command -v mpicc >/dev/null 2>&1 && command -v mpirun >/dev/null 2>&1; then
  if mpicc $CFLAGS -DUSE_MPI -o "$WORK/mpi" "$SRC" -lm 2>/dev/null; then HAVE_MPI=1; fi
fi

promoted_set() { cat "$1".rank*.fasta 2>/dev/null | grep '^>' | sort; }
counter() { grep -Eo "$2"'[[:space:]]*:[[:space:]]*[0-9]+' "$1" | grep -Eo '[0-9]+$' | head -1; }

echo "== 1. each backend emits a non-empty promoted subset =="
"$WORK/serial"  --input "$FASTA" $RUNOPTS --emit-promoted "$WORK/ser" >"$WORK/ser.log" 2>&1
"$WORK/threads" --input "$FASTA" $RUNOPTS --threads 4 --emit-promoted "$WORK/thr" >"$WORK/thr.log" 2>&1
ns=$(promoted_set "$WORK/ser" | wc -l | tr -d ' ')
nt=$(promoted_set "$WORK/thr" | wc -l | tr -d ' ')
[ "$ns" -ge 1 ] && ok "serial promoted $ns"  || bad "serial promoted 0"
[ "$nt" -ge 1 ] && ok "threads promoted $nt" || bad "threads promoted 0"

echo "== 2. frequency filter fires on the single-process (serial) pass =="
rej=$(counter "$WORK/ser.log" 'REJECT \(error\)')
[ "${rej:-0}" -ge 1 ] && ok "serial filter removed ${rej}" || bad "serial filter removed 0 (should flag outliers)"

echo "== 3. serial is drift-free: same fixture -> same promoted set on a re-run =="
"$WORK/serial" --input "$FASTA" $RUNOPTS --emit-promoted "$WORK/ser2" >/dev/null 2>&1
if diff -q <(promoted_set "$WORK/ser") <(promoted_set "$WORK/ser2") >/dev/null; then
  ok "serial promoted set is reproducible"
else
  bad "serial promoted set differs across identical runs"
fi

echo "== 4. threads(4) == mpi(4) bit-for-bit =="
if [ "$HAVE_MPI" = 1 ]; then
  mpirun --oversubscribe -np 4 "$WORK/mpi" --input "$FASTA" $RUNOPTS --emit-promoted "$WORK/mpi_o" >/dev/null 2>&1
  if diff -q <(promoted_set "$WORK/thr") <(promoted_set "$WORK/mpi_o") >/dev/null; then
    ok "threads(4) and mpi(4) produce an identical promoted-header set"
  else
    bad "threads(4) != mpi(4) -- backend divergence"
    diff <(promoted_set "$WORK/thr") <(promoted_set "$WORK/mpi_o") | head
  fi
else
  skip "MPI toolchain not found -- threads==mpi invariant not checked"
fi

echo "== 5. serial admit/reject is deterministic (golden regression) =="
adm=$(counter "$WORK/ser.log" 'admitted')
# Golden values are the measured, deterministic serial output for this exact
# fixture (N=600, seed 1234) at warmup 200. If you change the fixture or the
# admission math, re-measure and update these.
GOLD_ADM=594 GOLD_REJ=6
[ "${adm:-0}" = "$GOLD_ADM" ] && ok "serial admitted == $GOLD_ADM (golden)" \
                               || bad "serial admitted ${adm:-?} != golden $GOLD_ADM"
[ "${rej:-0}" = "$GOLD_REJ" ] && ok "serial removed == $GOLD_REJ (golden)" \
                               || bad "serial removed ${rej:-?} != golden $GOLD_REJ"

GATE="--min-len 200 --max-n-frac 0.5"   # admission off, so only novelty decides

echo "== 6. --version =="
v=$("$WORK/serial" --version 2>&1); rc=$?
if [ "$rc" = 0 ] && echo "$v" | grep -Eq '^kmer-diversity-sieve [0-9]+\.[0-9]+\.[0-9]+$'; then
  ok "serial reports '$v'"
else
  bad "--version printed '$v' (exit $rc)"
fi

echo "== 7. --output is the per-rank files in one =="
"$WORK/serial" --input "$FASTA" $RUNOPTS --output "$WORK/ser_one.fasta" >/dev/null 2>&1
cmp -s "$WORK/ser_one.fasta" "$WORK/ser.rank0.fasta" \
  && ok "serial --output == PREFIX.rank0.fasta" || bad "serial --output differs from --emit-promoted"
"$WORK/threads" --input "$FASTA" $RUNOPTS --threads 4 --output "$WORK/thr_one.fasta" >/dev/null 2>&1
cat "$WORK"/thr.rank0.fasta "$WORK"/thr.rank1.fasta "$WORK"/thr.rank2.fasta "$WORK"/thr.rank3.fasta \
  | cmp -s - "$WORK/thr_one.fasta" \
  && ok "threads(4) --output == rank0..rank3 concatenated" || bad "threads --output differs"
"$WORK/serial" --input "$FASTA" $RUNOPTS --output "$WORK/x" --emit-promoted "$WORK/y" >/dev/null 2>&1
[ $? = 1 ] && ok "--output with --emit-promoted is refused" || bad "--output with --emit-promoted was accepted"

echo "== 8. --no-month-partition collapses a sequence repeated across months =="
"$WORK/serial" --input "$FASTA" $GATE --emit-promoted "$WORK/mon"   >/dev/null 2>&1
"$WORK/serial" --input "$FASTA" $GATE --no-month-partition --emit-promoted "$WORK/nomon" >/dev/null 2>&1
n_on=$(promoted_set "$WORK/mon" | wc -l | tr -d ' ')
n_off=$(promoted_set "$WORK/nomon" | wc -l | tr -d ' ')
[ "$n_off" -ge 1 ] && [ "$n_off" -lt "$n_on" ] \
  && ok "partition off promotes fewer ($n_off < $n_on)" \
  || bad "partition off promoted $n_off, on promoted $n_on"

echo "== 9. --dedup drops exact duplicates and promotes the same set =="
"$WORK/serial" --input "$FASTA" $GATE --no-month-partition --dedup --emit-promoted "$WORK/dd" >"$WORK/dd.log" 2>&1
dup=$(counter "$WORK/dd.log" 'DUPLICATE \(exact\)')
[ "${dup:-0}" -ge 14 ] && ok "counted ${dup} exact duplicates" || bad "counted ${dup:-0} exact duplicates (fixture holds at least 14)"
cmp -s "$WORK/dd.rank0.fasta" "$WORK/nomon.rank0.fasta" \
  && ok "the promoted set is unchanged by --dedup" || bad "--dedup changed the promoted set"
grep -q 'DUPLICATE' "$WORK/ser.log" \
  && bad "the default report grew a DUPLICATE line" || ok "the default report is unchanged"

echo "== 10. --emit-by-record: whole headers, a shared header emitted once =="
python3 - "$WORK/hdr.fasta" <<'PY'
import random, sys
random.seed(7)
rnd = lambda: "".join(random.choice("ACGT") for _ in range(600))
a, b = rnd(), rnd()
near_b = b[:300] + ("A" if b[300] != "A" else "C") + b[301:]
long_hdr = "long|" + "x" * 300
with open(sys.argv[1], "w") as fh:
    fh.write(f">{long_hdr}\n{a}\n>shared name\n{b}\n>shared name\n{near_b}\n")
PY
"$WORK/serial"  --input "$WORK/hdr.fasta" $GATE --emit-promoted "$WORK/byhdr" >/dev/null 2>&1
"$WORK/serial"  --input "$WORK/hdr.fasta" $GATE --emit-by-record --output "$WORK/byrec.fasta" >/dev/null 2>&1
"$WORK/threads" --input "$WORK/hdr.fasta" $GATE --threads 2 --emit-by-record --output "$WORK/byrec_t.fasta" >/dev/null 2>&1
[ "$(grep -c '^>shared name$' "$WORK/byhdr.rank0.fasta")" = 2 ] \
  && ok "by header: the unpromoted record sharing a header is emitted too (the old behaviour)" \
  || bad "by header: expected the shared header twice"
[ "$(grep -c '^>shared name$' "$WORK/byrec.fasta")" = 1 ] && [ "$(grep -c '^>' "$WORK/byrec.fasta")" = 2 ] \
  && ok "by record: only the promoted record is emitted" || bad "by record: wrong records emitted"
# A fixed string, not x\{300\}: BSD grep (macOS) refuses a repetition count above 255
long_hdr=">long|$(head -c 300 /dev/zero | tr '\0' x)"
[ "$(grep -cxF "$long_hdr" "$WORK/byrec.fasta")" = 1 ] \
  && ok "by record: a 305-character header survives whole" || bad "by record: the long header was cut"
[ "$(grep -cxF "$long_hdr" "$WORK/byhdr.rank0.fasta")" = 0 ] \
  && ok "by header: the same header is cut at 255 (the old behaviour)" || bad "by header: long header not cut?"
[ "$(grep -c '^>' "$WORK/byrec_t.fasta")" = 2 ] \
  && ok "threads(2) by record emits the same two records" || bad "threads by record emitted $(grep -c '^>' "$WORK/byrec_t.fasta")"
if [ "$HAVE_MPI" = 1 ]; then
  mpirun --oversubscribe -np 2 "$WORK/mpi" --input "$FASTA" $GATE --output "$WORK/mpi_one.fasta" >/dev/null 2>&1
  [ $? = 1 ] && ok "the MPI build refuses --output" || bad "the MPI build accepted --output"
else
  skip "MPI toolchain not found -- the MPI refusal of --output/--emit-by-record not checked"
fi

echo "== 11. a shared run of k A (or T) is one shared k-mer, not a shared sketch =="
python3 - "$WORK" <<'PY'
import random, sys
random.seed(11)
work = sys.argv[1]
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
# Unrelated sequences: no two share more than chance. In `polya` each also holds a run of
# 31 A or 31 T (one canonical 31-mer, code 0); `plain` is the same sequences without it.
seqs = [rnd(600) for _ in range(12)]
with open(f"{work}/polya.fasta", "w") as a, open(f"{work}/plain.fasta", "w") as b:
    for i, s in enumerate(seqs):
        run = ("A" if i % 2 else "T") * 31
        a.write(f">r{i}\n{s[:300]}G{run}C{s[300:]}\n")
        b.write(f">r{i}\n{s[:300]}GC{s[300:]}\n")
PY
for k in 31 15; do
  "$WORK/serial" --input "$WORK/polya.fasta" $GATE --k $k --no-month-partition --emit-by-record --output "$WORK/polya_$k.fasta" >/dev/null 2>&1
  "$WORK/serial" --input "$WORK/plain.fasta" $GATE --k $k --no-month-partition --emit-by-record --output "$WORK/plain_$k.fasta" >/dev/null 2>&1
  np=$(grep -c '^>' "$WORK/polya_$k.fasta"); nq=$(grep -c '^>' "$WORK/plain_$k.fasta")
  [ "$nq" = 12 ] && [ "$np" = 12 ] \
    && ok "k=$k: all 12 unrelated sequences are promoted, with the run ($np) and without ($nq)" \
    || bad "k=$k: promoted $np of 12 with a poly-A/T run, $nq of 12 without"
done

echo
if [ "$FAIL" = 0 ]; then echo "e2e: ALL CHECKS PASSED"; else echo "e2e: FAILURES ABOVE"; fi
exit $FAIL
