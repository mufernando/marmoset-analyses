#!/usr/bin/awk -f

BEGIN {
    FS=OFS="\t"
}

{
    #  Swap sample IDs if they are out of order
    if ($1 > $2) {
        temp_id = $1
        $1 = $2
        $2 = temp_id
    }
    print $0
}