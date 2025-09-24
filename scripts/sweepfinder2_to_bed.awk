#!/usr/bin/awk -f


BEGIN {
    OFS="\t"
    
    if (chrom == "") {
        print "Error: chrom parameter is required" > "/dev/stderr"
        exit 1
    }
    if (chrom_size == "" || chrom_size <= 0) {
        print "Error: chrom_size parameter is required and must be > 0" > "/dev/stderr"
        exit 1
    }
    if (window_size == "" || window_size <= 0) {
        print "Error: window_size parameter is required and must be > 0" > "/dev/stderr"
        exit 1
    }
}

# Skip header
NR > 1 {
    pos = $1
    start = pos - window_size
    if (start < 1) start = 1
    
    end = pos + window_size
    if (end > chrom_size) end = chrom_size
    
    printf "%s\t%d\t%d\t%s\t%s\n", chrom, start, end, $2, $3
}