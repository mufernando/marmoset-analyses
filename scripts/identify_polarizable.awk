#!/usr/bin/awk -f

BEGIN {
    FS = OFS = "\t";
    if (ARGC < 4) {
        print "Usage: ./identify_polarizable.awk <input_file> <polarizable_pos_output> <swap_pos_output> <unpolarizable_bed_output>";
        exit 1;
    }
    polarizable_pos_file = ARGV[2];
    swap_pos_file = ARGV[3];
    unpolarizable_bed_file = ARGV[4];
    ARGV[2] = ARGV[3] = ARGV[4] = "";
}

{
    # Replace '|' with '/' in fields 5 and 6
    gsub(/\|/, "/", $5);
    gsub(/\|/, "/", $6);

    # If fields 5 and 6 are identical
    if ($5 == $6) {
        print $1, $2 - 1, $2 > polarizable_pos_file;
        
        # If fields 5 and 6 are both "1/1"
        if ($5 == "1/1") {
            print $1, $2 > swap_pos_file;
        }
    } else {
        # Save unpolarizable SNPs to BED file
        print $1, $2 - 1, $2 > unpolarizable_bed_file;
    }
}