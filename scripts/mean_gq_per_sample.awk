BEGIN { FS="\t"; OFS="\t" }
NR == 1 {
    for (i = 3; i <= NF; i++) {
        col[i] = $i
    }
    next
}
{
    for (i = 3; i <= NF; i++) {
        sum[i] += $i
        count[i]++
    }
}
END {
    for (i = 3; i <= NF; i++) {
        mean[i] = sum[i] / count[i]
        header = (header ? header OFS : "") col[i]
        mean_row = (mean_row ? mean_row OFS : "") mean[i]
    }
    print header
    print mean_row
}