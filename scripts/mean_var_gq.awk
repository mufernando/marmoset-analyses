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
        sqsum[i] += $i * $i
        count[i]++
    }
}
END {
    for (i = 3; i <= NF; i++) {
        mean[i] = sum[i] / count[i]
        sd[i] = sqrt((sqsum[i] - sum[i] * sum[i] / count[i]) / (count[i] - 1))
        printf "%s\t%f\t%f\n", col[i], mean[i], sd[i]
    }
}