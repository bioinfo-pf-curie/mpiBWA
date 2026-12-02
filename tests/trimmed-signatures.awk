# Extract primary read identities or high-confidence mapping signatures.
BEGIN { FS = OFS = "\t" }
/^@/ { next }
{
    flag = $2
    if (int(flag / 256) % 2 || int(flag / 2048) % 2) next
    first = int(flag / 64) % 2
    second = int(flag / 128) % 2
    if (first + second != 1) {
        print "Invalid paired-read flags for " $1 > "/dev/stderr"
        exit 1
    }
    mate = first ? 1 : 2
    if (mode == "ids") print $1, mate
    else if (mode == "high" && !(int(flag / 4) % 2) && $5 >= 30)
        print $1, mate, int(flag / 16) % 2, $3, $4, $6
}
