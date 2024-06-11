#!/usr/bin/awk -f

BEGIN {
    FS = "\t";
    OFS = "\t";
}

# Ignore header lines
!/^#/ {
    chrom = $1;
    start = $2 - 1; # Convert 1-based to 0-based
    end = start + length($4); # Default end position if END is not found; deals with deletions!

    # Extract END from INFO field
    if (match($8, /END=([0-9]+)/, arr)) {
        end = arr[1];
    }
    
    print chrom, start, end;
}
