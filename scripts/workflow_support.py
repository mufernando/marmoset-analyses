import math

def create_bin_string(max_cov = 180):
    return "0:5:10" + ":" + ":".join([str(i) for i in range(10, max_cov+1, 10)]) + ":"

def get_callable_bins(sample_depth, bin_string=None, lower_factor=3, upper_factor=3):
    """
    This function will take a sample depth and (optionally a string with bins;
    e.g., "0:5:10:40:") and return a list of bins that are considered callable 
    for the given sample depth. The sample depth is rounded to the nearest 
    multiple of five. A bin is defined as callable if 
    bin_low < sample_depth/lower_factor and bin_high > sample_depth*upper_factor.
    I assume the first bin should NEVER be included in the list of callable bins.
    For a bin_string = "0:5:10:40:" and sample_depth = 10, the function should return
    ["5:10", "10:40"].
    """

    # If bin_string is not provided, use the default bin string
    if not bin_string:
        bin_string = create_bin_string()

    def _get_bins(bin_string):
        # Split the string by ':' to get individual boundaries
        boundaries = bin_string.split(':')

        # Create bin ranges from the boundaries and exclude the first bin
        bins = [f"{boundaries[i]}:{boundaries[i+1]}" for i in range(1, len(boundaries)-1)]

        # Ensure the last bin is properly formatted (e.g., "160:")
        bins[-1] = f"{boundaries[-2]}:"

        return bins
    
    bins = _get_bins(bin_string)
    # Round sample_depth to the nearest multiple of 5
    rounded_depth = round(sample_depth / 5) * 5

    # Calculate the range for coverage bins
    lower_bound = rounded_depth / lower_factor
    upper_bound = rounded_depth * upper_factor

    # Function to parse bin ranges and filter them
    def _parse_bin(bin_range):
        start, end = bin_range.split(':')
        start = float(start) if start else -math.inf
        end = float(end) if end else math.inf
        return start, end

    # Filter bins that fall within the calculated range
    filtered_bins = [bin_range for bin_range in bins if _parse_bin(bin_range)[1] > lower_bound and _parse_bin(bin_range)[0] < upper_bound]
    print(f"Sample Depth: {sample_depth}, Rounded depth: {rounded_depth}")
    print(f"Filtered Bins: {filtered_bins}")
    return filtered_bins