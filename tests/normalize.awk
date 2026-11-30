# Ignore headers, record order (sorted by the caller), and BWA's MQ tag.
# Sort optional tags within each record to avoid comparing tag ordering.
BEGIN { FS = OFS = "\t" }
/^@/ { next }
NF < 11 {
    print "Invalid SAM record: " $0 > "/dev/stderr"
    exit 1
}
{
    n = 0
    for (i = 12; i <= NF; i++)
        if ($i !~ /^MQ:/) {
            tag = $i
            j = n
            while (j > 0 && tags[j] > tag) {
                tags[j + 1] = tags[j]
                j--
            }
            tags[j + 1] = tag
            n++
        }
    line = $1
    for (i = 2; i <= 11; i++) line = line OFS $i
    for (i = 1; i <= n; i++) line = line OFS tags[i]
    print line
}
