#!/usr/bin/awk -f

/^track/ {
    # Extract individual ID from the track name line
    match($0, /Ind: ([^ ]+)/, arr)
    ind = arr[1]
    next
}

{
    # Print the line with the sample ID appended, separated by a tab
    print $0 "\t" ind
}