import math
import tqdm
from joblib import Parallel
import polars as pl

def get_element_from_df(key, df, target_col="bcram_path", key_col="mcc_id"):
    """
    Get the value of a column from a DataFrame where the key column matches the key.
    """
    sub = df.filter(pl.col(key_col) == key)
    assert sub.shape[0] == 1
    return sub[target_col][0]

def read_admixture_cv(file_path):
    K_values = []
    CV_errors = []
    
    with open(file_path, 'r') as file:
        for line in file:
            parts = line.split(':')
            K_part = parts[0].strip()
            CV_part = parts[1].strip()
            
            K = int(K_part.split('=')[1].strip()[:-1])
            CV_error = float(CV_part)
            
            K_values.append(K)
            CV_errors.append(CV_error)
    
    return K_values, CV_errors

class ParallelTqdm(Parallel):
    """joblib.Parallel, but with a tqdm progressbar
    from gist: https://gist.github.com/tsvikas/5f859a484e53d4ef93400751d0a116de

    Additional parameters:
    ----------------------
    total_tasks: int, default: None
        the number of expected jobs. Used in the tqdm progressbar.
        If None, try to infer from the length of the called iterator, and
        fallback to use the number of remaining items as soon as we finish
        dispatching.
        Note: use a list instead of an iterator if you want the total_tasks
        to be inferred from its length.
    desc: str, default: None
        the description used in the tqdm progressbar.
    disable_progressbar: bool, default: False
        If True, a tqdm progressbar is not used.
    show_joblib_header: bool, default: False
        If True, show joblib header before the progressbar.
    Removed parameters:
    -------------------
    verbose: will be ignored
    Usage:
    ------
    >>> from joblib import delayed
    >>> from time import sleep
    >>> ParallelTqdm(n_jobs=-1)([delayed(sleep)(.1) for _ in range(10)])
    80%|████████  | 8/10 [00:02<00:00,  3.12tasks/s]
    """

    def __init__(
        self,
        *,
        total_tasks: int | None = None,
        desc: str | None = None,
        disable_progressbar: bool = False,
        show_joblib_header: bool = False,
        **kwargs
    ):
        if "verbose" in kwargs:
            raise ValueError(
                "verbose is not supported. "
                "Use show_progressbar and show_joblib_header instead."
            )
        super().__init__(verbose=(1 if show_joblib_header else 0), **kwargs)
        self.total_tasks = total_tasks
        self.desc = desc
        self.disable_progressbar = disable_progressbar
        self.progress_bar: tqdm.tqdm | None = None

    def __call__(self, iterable):
        try:
            if self.total_tasks is None:
                # try to infer total_tasks from the length of the called iterator
                try:
                    self.total_tasks = len(iterable)
                except (TypeError, AttributeError):
                    pass
            # call parent function
            return super().__call__(iterable)
        finally:
            # close tqdm progress bar
            if self.progress_bar is not None:
                self.progress_bar.close()

    __call__.__doc__ = Parallel.__call__.__doc__

    def dispatch_one_batch(self, iterator):
        # start progress_bar, if not started yet.
        if self.progress_bar is None:
            self.progress_bar = tqdm.tqdm(
                desc=self.desc,
                total=self.total_tasks,
                disable=self.disable_progressbar,
                unit="tasks",
            )
        # call parent function
        return super().dispatch_one_batch(iterator)

    dispatch_one_batch.__doc__ = Parallel.dispatch_one_batch.__doc__

    def print_progress(self):
        """Display the process of the parallel execution using tqdm"""
        # if we finish dispatching, find total_tasks from the number of remaining items
        if self.total_tasks is None and self._original_iterator is None:
            self.total_tasks = self.n_dispatched_tasks
            self.progress_bar.total = self.total_tasks
            self.progress_bar.refresh()
        # update progressbar
        self.progress_bar.update(self.n_completed_tasks - self.progress_bar.n)


def create_bin_string(max_cov = 180):
    return "0:5:10:20" + ":" + ":".join([str(i) for i in range(30, max_cov+1, 20)]) + ":"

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