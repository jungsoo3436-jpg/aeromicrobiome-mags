# Filter a minimap2 SAM stream (single reads, short-read mode).
# Keeps primary alignments with >=95% identity (1 - NM / alignment length)
# over >=90% of the read, passes the SAM header through, and writes one
# summary line per sample: sample, total reads, reads mapped, reads passing.
# Usage: awk -v sample=S -v summary=FILE -f filter_pass_id95.awk
BEGIN { FS = "\t" }
/^@/ { print; next }
{
  if (and($2, 2304)) next
  tot++
  if (and($2, 4)) next
  map++
  nm = -1
  for (i = 12; i <= NF; i++) if ($i ~ /^NM:i:/) { nm = substr($i, 6) + 0; break }
  c = $6; aln = 0; q = 0; clip = 0
  while (match(c, /^[0-9]+[MIDNSHP=X]/)) {
    n = substr(c, 1, RLENGTH - 1) + 0; op = substr(c, RLENGTH, 1)
    if (op == "M" || op == "=" || op == "X" || op == "I") { aln += n; q += n }
    else if (op == "D") { aln += n }
    else if (op == "S" || op == "H") { clip += n }
    c = substr(c, RLENGTH + 1)
  }
  if (nm < 0 || aln == 0) next
  if (1 - nm / aln >= 0.95 && q / (q + clip) >= 0.90) { pass++; print }
}
END { printf "%s\t%d\t%d\t%d\n", sample, tot, map, pass > summary }
