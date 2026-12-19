"""Collection of helper functions for OA package

@author: Pieter Eendebak <pieter.eendebak@gmail.com>
"""

# %% Load packages

import fileinput
import functools
import logging
import math
import operator
import os
import re
import subprocess
import sys
import tempfile
import time
import traceback
import warnings
import webbrowser
from time import gmtime, strftime
from typing import Any, Literal

import dateutil.parser
import numpy as np
import oalib

import oapackage
from oapackage import markup


def _matplotlib():
    """Import matplotlib on first use, so that `import oapackage` works without it (e.g. in Pyodide)."""
    import matplotlib
    import matplotlib.pyplot as plt

    return matplotlib, plt


def deprecated(func):
    """Decorator to mark a function as deprecated

    A :class:`DeprecationWarning` is emitted when the function is called.

    Args:
        func: function to mark as deprecated
    Returns:
        Wrapped function
    """
    return warnings.deprecated(f"Call to deprecated function {func.__name__}.")(func)


# %%

_applocalqt = None


def monitorSizes(verbose: int = 0) -> list[list[int]]:
    """Return monitor sizes

    On Windows the size of the primary monitor is returned. On other platforms the monitors are queried using Qt.
    If no Qt bindings are available, a single monitor of 1280x720 is assumed.

    Args:
        verbose: verbosity level
    Returns:
        For each monitor a list with x, y, width and height
    """
    global _applocalqt
    if sys.platform == "win32":
        import ctypes

        user32 = ctypes.windll.user32
        wa = [[0, 0, user32.GetSystemMetrics(0), user32.GetSystemMetrics(1)]]
    else:
        try:
            import qtpy.QtWidgets
        except Exception:
            # no Qt support
            return [[0, 0, 1280, 720]]
        app = qtpy.QtWidgets.QApplication.instance()
        if app is None:
            # keep a reference, otherwise the application is garbage collected
            _applocalqt = app = qtpy.QtWidgets.QApplication([])
        geometries = [screen.geometry() for screen in app.screens()]
        wa = [[g.x(), g.y(), g.width(), g.height()] for g in geometries]

    if verbose:
        for ii, w in enumerate(wa):
            print("monitor %d: %s" % (ii, str(w)))
    return wa


def guitest_monitorSizes():
    sizes = monitorSizes()
    assert isinstance(sizes, list)


def _set_window_geometry(manager, x: float, y: float, w: float, h: float) -> bool:
    """Set position and size of the window of a matplotlib figure manager

    The type of window is detected from the methods it offers, so no knowledge of backend names is needed.

    Returns:
        True if the window geometry was set. False for backends without a window (e.g. agg, inline)
    """
    window = getattr(manager, "window", None)
    if window is None:
        return False
    x, y, w, h = int(x), int(y), int(w), int(h)
    if hasattr(window, "setGeometry"):  # Qt
        window.setGeometry(x, y, w, h)
    elif hasattr(window, "SetPosition"):  # wx
        window.SetPosition((x, y))
        window.SetSize((w, h))
    elif hasattr(window, "wm_geometry"):  # Tk
        window.wm_geometry(f"{w}x{h}+{x}+{y}")
    else:
        return False
    return True


def tilefigs(lst, geometry, ww=None, raisewindows: bool = False, tofront: bool = False, verbose: int = 0) -> None:
    """Tile figure windows on a specified area

    Args:
        lst (list): figure numbers of the figures to tile
        geometry (tuple): number of columns and rows of the tiling
        ww (None or list): area to use as x, y, width, height. If None, use the last monitor
        raisewindows: If True, raise the windows
        tofront: If True, make each of the figures the current figure
        verbose: verbosity level
    """
    _, plt = _matplotlib()
    if ww is None:
        ww = monitorSizes()[-1]

    w = ww[2] / geometry[0]
    h = ww[3] / geometry[1]

    if verbose:
        print(f"tilefigs: ww {str(ww)}, w {w} h {h}")
    for ii, f in enumerate(lst):
        if not plt.fignum_exists(f):
            continue
        fig = plt.figure(f)
        manager = fig.canvas.manager
        iim = ii % (geometry[0] * geometry[1])
        ix = iim % geometry[0]
        iy = iim // geometry[0]
        x = ww[0] + ix * w
        y = ww[1] + iy * h
        if verbose:
            print(f"ii {ii}: {ix} {iy}: f {f}: {x} {y} {w} {h}")
        try:
            _set_window_geometry(manager, x, y, w, h)
            if raisewindows and hasattr(manager.window, "raise_"):
                manager.window.raise_()
        except Exception as ex:
            print(f"tilefigs: problem with window manager of figure {f}")
            logging.exception(ex)
        if tofront:
            plt.figure(f)


def plot2Dline(line, *args, **kwargs) -> None:
    """Plot a 2D line in a matplotlib figure

    Args:
        line (array): line in homogeneous coordinates: the points (x, y) with line[0]*x + line[1]*y + line[2] = 0
        args, kwargs: passed to matplotlib.pyplot.plot
    """
    matplotlib, plt = _matplotlib()
    if np.abs(line[1]) > 0.001:
        xx = plt.xlim()
        xx = np.array(xx)
        yy = (-line[2] - line[0] * xx) / line[1]
        plt.plot(xx, yy, *args, **kwargs)
    else:
        yy = np.array(plt.ylim())
        xx = (-line[2] - line[1] * yy) / line[0]
        plt.plot(xx, yy, *args, **kwargs)


# %% Make nice plots


def niceplot(
    ax,
    fig=None,
    despine: bool = True,
    verbose: int = 0,
    figurebg: bool = True,
    tightlayout: bool = True,
    legend=None,
    almost_black: str = "#222222",
) -> None:
    """Create a good looking plot

    The code:
        - removes spines
        - makes legend and spines lighter
        - makes legend lighter

    Args:
        ax: matplotlib axes to adjust
        fig: matplotlib figure of the axes, or None
        despine: If True, remove the top and right spines
        verbose: verbosity level
        figurebg: If True, set the figure background to white
        tightlayout: If True, apply a tight layout to the figure
        legend: matplotlib legend to adjust, or None
        almost_black: color to use for the spines and the legend texts
    """
    matplotlib, plt = _matplotlib()

    if verbose:
        print("niceplot: remove spines")

    spines_to_keep = ["bottom", "left"]
    if despine:
        spines_to_remove = ["top", "right"]
        for spine in spines_to_remove:
            ax.spines[spine].set_visible(False)
    else:
        spines_to_keep += ["top", "right"]
    ax.get_xaxis().tick_bottom()
    ax.get_yaxis().tick_left()

    if verbose:
        print("niceplot: reduce spine intensity")

    for spine in spines_to_keep:
        ax.spines[spine].set_linewidth(0.5)
        ax.spines[spine].set_color(almost_black)

    ax.tick_params(axis="both", direction="out")

    if legend is not None:
        if verbose:
            print("niceplot: adjust legend")

        # Remove the line around the legend box, and instead fill it with a light grey
        # Also only use one point for the scatterplot legend because the user will
        # get the idea after just one, they don't need three.
        light_grey = np.array([241 / 255] * 3)
        rect = legend.get_frame()
        rect.set_facecolor(light_grey)
        middle_grey = np.array([151 / 255] * 3)
        rect.set_edgecolor(middle_grey)
        # rect.set_linewidth(0.0)

        # Change the legend label colors to almost black, too
        texts = legend.texts
        for t in texts:
            t.set_color(almost_black)

    if (fig is not None) and tightlayout:
        fig.tight_layout(pad=1.0)

    if figurebg and fig is not None:
        fig.set_facecolor("w")

    plt.draw()
    plt.show()


def enlargelims(factor: float = 1.05) -> None:
    """Enlarge the limits of a plot

    Args:
        factor: factor by which to make the plot margins wider
    """
    matplotlib, plt = _matplotlib()
    xl = plt.xlim()
    d = (factor - 1) * (xl[1] - xl[0]) / 2
    xl = (xl[0] - d, xl[1] + d)
    plt.xlim(xl)
    yl = plt.ylim()
    d = (factor - 1) * (yl[1] - yl[0]) / 2
    yl = (yl[0] - d, yl[1] + d)
    plt.ylim(yl)


# %%


def helmert_contrasts(number_of_levels: int, verbose: int = 0) -> np.ndarray:
    """Calculate Helmert contrasts for a given number of levels

    The Helmert contrasts are orthogonal and normalized such that the square equals the number of levels.

    Args:
        number_of_levels: number of levels of the factor
        verbose: verbosity level
    Returns:
        Array of size number_of_levels x (number_of_levels - 1) with the calculated Helmert contrasts
    """
    N = number_of_levels
    meoffset = 0
    md = number_of_levels - 1

    main_effects = np.zeros((number_of_levels, md))
    Z = np.zeros((number_of_levels, md + 1))

    for value in range(number_of_levels):
        for ii in range(md + 1):
            Z[value, ii] = value > ii - 1

        # make Helmert contrasts (these are automatically orthogonal)
        Z[value, 0] = 1
        if value > 0:
            Z[value, value] = value

        for q in range(1, value):
            Z[value, q] = 0
        for q in range(value + 1, md + 1):
            Z[value, q] = -1

    if verbose:
        print(f"helmert_contrasts: {number_of_levels}\n")
        print("Z (initial creation)")
        print(Z)

    # normalize the contrasts
    for ii in range(md):
        normalization = Z[:, (ii + 1)].T.dot(Z[:, ii + 1])
        if verbose:
            print(f"helmert_contrasts: normalize number_of_levels tmp: {normalization} ")
        main_effects[:, meoffset + ii : (meoffset + ii + 1)] = (
            np.sqrt(N) * Z[:, (ii + 1) : (ii + 2)] / np.sqrt(normalization)
        )

    return main_effects


def selectParetoArrays(array_list, pareto_object):
    """Select arrays using a Pareto object

    Args:
        array_list (list): list of arrays
        pareto_object (object): oapackage Pareto object
    Returns:
        list: list with all Pareto optimal designs
    """
    paretoarrays = oalib.arraylist_t()
    paretoidx = np.array(pareto_object.allindices())
    ww = oalib.longVector(tuple(paretoidx.tolist()))
    oalib.selectArrays(array_list, ww, paretoarrays)
    return paretoarrays


def joinArrayLists(ww):
    """Concatenate a list of array lists into a single list

    Args:
        ww (list): list of array lists
    Returns:
        arraylist_t: list with all the arrays
    """
    ll = oalib.arraylist_t()
    for w in ww:
        for al in w:
            ll.push_back(al)
    return ll


def createPareto(dds: np.ndarray, verbose: int = 1):
    """Create Pareto object from dataset

    Args:
        dds: array with in each row the values of a single element
        verbose: verbosity level
    Returns:
        ParetoDoubleLong: Pareto object. The indices of the object are the row indices of the dataset
    """
    pp = oapackage.ParetoDoubleLong()

    for ii in range(dds.shape[0]):
        pp.addvalue(dds[ii, :].astype(np.float64), ii)

    if verbose:
        pp.show(verbose)
    return pp


# %% Utils


def static_var(varname: str, value: Any):
    """Helper function to create a static variable"""

    def decorate(func):
        setattr(func, varname, value)
        return func

    return decorate


@static_var("time", 0)
def tprint(string: str, dt: float = 1, output: bool = False) -> bool | None:
    """Print progress of a loop every dt seconds

    Args:
        string: text to print
        dt: minimal time in seconds between two prints
        output: If True, return whether the text was printed
    Returns:
        If output is True whether the text was printed, otherwise None
    """
    if (time.time() - tprint.time) > dt:
        print(string)
        tprint.time = time.time()
        return True if output else None
    return False if output else None


def timeString(tt: time.struct_time | None = None) -> str:
    """Return a string with the current time or specified time

    Args:
        tt (struct_time or None): time to convert
    Returns:
        Formatted time
    """
    if tt is None:
        tt = gmtime()
    ts = strftime("%Y-%m-%d %H:%M:%S", tt)
    return ts


def findfilesR(directory: str, pattern: str) -> list[str]:
    """Get a list of files (recursive)

    Args:
        directory: directory to search
        pattern: regular expression matched against the start of the full path of each file
    Returns:
        List of matched files
    """
    lst = []
    for root, _, files in os.walk(directory, topdown=False):
        lst += [os.path.join(root, f) for f in files]
    rr = re.compile(pattern)
    lst = [filename for filename in lst if re.match(rr, filename)]
    return lst


def findfiles(directory: str, pattern: str | None = None) -> list[str]:
    """Get a list of files

    Args:
        directory: directory to search
        pattern: regular expression matched against the start of each filename. If None, return all files
    Returns:
        List of matched files
    """
    lst = os.listdir(directory)
    if pattern is not None:
        rr = re.compile(pattern)
        lst = [filename for filename in lst if re.match(rr, filename)]
    return lst


def finddirectories(directory: str, pattern: str | None = None) -> list[str]:
    """Get a list of directories

    Args:
        directory: directory to search
        pattern: regular expression matched against the start of each name. If None, return all directories
    Returns:
        List of matched directories
    """
    lst = os.listdir(directory)
    if pattern is not None:
        rr = re.compile(pattern)
        lst = [filename for filename in lst if re.match(rr, filename)]
    lst = [filename for filename in lst if os.path.isdir(os.path.join(directory, filename))]
    return lst


def oainfo(filename: str, verbose: int = 1) -> None:
    """Print information about a file containing arrays"""
    af = oapackage.arrayfile_t(filename, verbose)
    print(af.showstr())
    af.closefile()


def oaIsBinary(filename: str) -> bool:
    """Return true if array file is in binary format"""
    af = oapackage.arrayfile_t(filename)
    ret = af.isbinary()
    af.closefile()
    return ret


def fac(n: int) -> int:
    """Return n! (factorial)

    Args:
        n: number to calculate factorial
    Returns:
        Factorial of number
    """
    return math.factorial(n)


def choose(n: int, k: int) -> int:
    """Return n choose k

    In contrast to :func:`math.comb` negative values of n are accepted.
    """
    ntok = 1
    for t in range(min(k, n - k)):
        ntok = ntok * (n - t) // (t + 1)
    return ntok


def array2latex(
    X,
    header: bool = True,
    hlines=(),
    floatfmt: str = "%g",
    comment: str | None = None,
    hlinespace: None | float = None,
    mode: Literal["tabular", "psmallmatrix", "pmatrix"] = "tabular",
    tabchar: str = "c",
) -> str:
    """Convert numpy array to Latex tabular or matrix

    Args:
        X (array): array to be converted
        header: If True, add the begin and end of the Latex environment
        hlines (list): indices of rows after which to add a horizontal line
        floatfmt: format specifier for the numeric elements
        comment (None, str or list): comment to include at the start of the output
        hlinespace: If not None, the amount of vertical space (in ex) to add after each horizontal line
        mode: type of Latex environment to generate
        tabchar: column specification for the tabular environment. The last character is repeated if needed
    Returns:
        String with the Latex code
    """
    ss = ""
    if comment is not None:
        if isinstance(comment, list):
            for line in comment:
                ss += f"% {str(line)}\n"
        else:
            ss += f"% {str(comment)}\n"
    if header:
        match mode:
            case "tabular":
                if len(tabchar) == 1:
                    cc = tabchar * X.shape[1]
                else:
                    cc = tabchar + tabchar[-1] * (X.shape[1] - len(tabchar))
                ss += f"\\begin{{tabular}}{{{cc}}}" + chr(10)
            case "psmallmatrix":
                ss += "\\begin{psmallmatrix}" + chr(10)
            case "pmatrix":
                ss += "\\begin{pmatrix}" + chr(10)
            case _:
                raise ValueError(f"mode {mode} is invalid")
    for ii in range(X.shape[0]):
        r = X[ii, :]
        if isinstance(r[0], str):
            ss += " & ".join([f"{x}" for x in r])
        else:
            ss += " & ".join([floatfmt % x for x in r])
        if ii < (X.shape[0]) - 1 or not header:
            ss += "  \\\\" + chr(10)
        else:
            ss += "  " + chr(10)
        if ii in hlines:
            ss += r"\hline" + chr(10)
            if hlinespace is not None:
                ss += f"\\rule[+{hlinespace:.2f}ex]{{0pt}}{{0pt}}"
    if header:
        match mode:
            case "tabular":
                ss += "\\end{tabular}"
            case "psmallmatrix":
                ss += "\\end{psmallmatrix}" + chr(10)
            case "pmatrix":
                ss += "\\end{pmatrix}" + chr(10)
            case _:
                raise ValueError(f"mode {mode} is invalid")
    return ss


def array2html(
    X,
    header: int = 1,
    tablestyle: str = "border-collapse: collapse;",
    trclass: str | list[str] = "",
    tdstyle: str = "",
    trstyle: str | list[str] = "",
    thstyle: str = "",
):
    """Convert Numpy array to HTML table

    The elements of the array can be tuples of a value and a style for the cell.

    Args:
        X (array): array to be converted
        header: If nonzero, use the first row of the array as header
        tablestyle: style for the table
        trclass: class for the rows, or a list with a class for each row
        tdstyle: style for the cells
        trstyle: style for the rows, or a list with a style for each row
        thstyle: style for the header cells
    Returns:
        markup.page: generated table in HTML
    """
    page = markup.page()
    page.add("<!-- Created by array2html -->\n")
    page.table(style=tablestyle)
    offset = 0
    nc = X.shape[1]
    nr = X.shape[0]

    if isinstance(trstyle, str):
        trstyle = [trstyle] * nr
    if isinstance(trclass, str):
        trclass = [trclass] * nr

    ri = 0
    if header:
        page.tr(style="font-weight: bold; border-bottom: solid 1px black;" + trstyle[ri], class_=trclass[ri])
        ri = ri + 1
        for ii in range(nc):
            if isinstance(X[offset, ii], tuple):
                print("array2html: tuple instance")
                page.th(X[offset, ii][0], style=thstyle + X[offset, ii][1])
            else:
                page.th(X[offset, ii], style=thstyle)
        page.tr.close()
        offset = offset + 1

    nr = X.shape[0] - offset
    for _ in range(nr):
        page.tr(style=trstyle[ri], class_=trclass[ri])
        for ii in range(nc):
            if isinstance(X[offset, ii], tuple):
                page.td(X[offset, ii][0], style=tdstyle + X[offset, ii][1])
            else:
                page.td(X[offset, ii], style=tdstyle)

        page.tr.close()
        offset = offset + 1
        ri = ri + 1
    page.table.close()
    return page


def write_text_arrayfile(filename: str, designs: list[Any], comment: str | None = None) -> None:
    """Write designs to disk in text format

    Args:
        filename: output file
        designs: list of designs. All designs should have the same number of rows and columns
        comment: comment to add to the file, can contain multiple lines
    """
    nrows = designs[0].n_rows
    ncols = designs[0].n_columns
    afile = oapackage.oalib.arrayfile_t(filename, nrows, ncols, len(designs), oapackage.oalib.ATEXT, 8)
    if comment is not None:
        for c in comment.split("\n"):
            afile.add_comment(c)
    afile.append_arrays(designs)
    afile.closefile()


def arrayfile_generator(afile: str):
    """Return generator to read all arrays in the array file

    Args:
        afile: name of the array file
    Yields:
        The arrays in the file
    """
    af = oapackage.arrayfile_t(afile)

    na = af.narrays
    for ii in range(na):
        yield af.readnext()
    af.closefile()


def runcommand(
    cmd: str,
    dryrun: int | bool = 0,
    idstr: str | None = None,
    verbose: int = 1,
    logfile: str | None = None,
    shell: bool = True,
) -> int | None:
    """Run specified command in external environment

    Args:
        cmd: Command to execute
        dryrun: If True, do not execute the command
        idstr: If not None, an identifier that is echoed before the command is executed
        verbose: verbosity level
        logfile: If not None, the command is appended to this file
        shell: If True, execute the command through the shell

    Returns:
        Return value of the command
    """
    if idstr is not None:
        cmd = f'echo "idstr: {idstr}";\n' + cmd
    if verbose >= 2:
        print(f"cmd: {cmd}")
    r: int | None = 0
    if not dryrun:
        process = subprocess.Popen(cmd, bufsize=1, stdout=subprocess.PIPE, shell=shell)
        for jj in range(10000000):
            r = process.poll()
            assert process.stdout is not None
            line_bytes = process.stdout.readline()
            line = line_bytes.decode(encoding="UTF-8")
            if verbose >= 2:
                print(f"runcommand: jj {jj}")
            if verbose >= 3:
                print(f'runcommand: jj {jj}: "{line}"')
            if len(line) == 0:
                if verbose >= 2:
                    print(f"runcommand: len(line) {len(line)}")

                break

            if r is not None:
                break
            if jj > 20000000:
                print("error: early abort of runcommand")
                break
            sys.stdout.write(str(line))
            if jj % 2 == 0:
                sys.stdout.flush()
            if verbose >= 2:
                print("end of loop...")
        r = process.poll()
        if not r == 0:
            print(f"runcommand: cmd returned error! r={str(r)}")
            print(cmd)
            return r
    elif verbose >= 2 or (verbose and logfile is None):
        print(f"### dryrun of {idstr}\n{cmd}\n###\n")
    if logfile is not None:
        with open(logfile, "a") as fid:
            fid.write("\n###\n")
            fid.write(cmd)

    return r


def getArrayFile(afile: str) -> str:
    """Return path to an array file

    If the file does not exist but a gzip compressed version does, the path to the compressed file is returned.

    Args:
        afile: path to the array file
    Returns:
        Path to the array file or the compressed array file
    """
    afilegz = afile + ".gz"
    if not os.path.exists(afile) and os.path.exists(afilegz):
        return afilegz
    return afile


def checkOAfile(afile: str, verbose: int = 0) -> str | None:
    """Return the filename of an array file if the file can be opened

    Automatically check for compressed array files

    Args:
        afile: location of array file
        verbose: verbosity level
    Returns:
        Name of the file that was opened (this can be the compressed file), or None if the file could not be opened
    """
    af = oapackage.arrayfile_t(afile, verbose)
    try:
        return af.filename if af.isopen() else None
    finally:
        af.closefile()


def checkArrayFile(afile: str, cache: int = 1) -> bool:
    """Check whether an array file exists

    If the file does not exist, check whether a compressed file does exist

    Args:
        afile: location of array file
        cache: 0 (always return False), 1 (check), -1 (always return True)
    Returns:
        True if the file exists
    """
    if cache == -1:
        return True
    if cache == 0:
        return False

    if os.path.exists(afile):
        return True
    if afile.endswith(".oa"):
        return os.path.exists(afile + ".gz")
    return False


def isstr(s: Any) -> bool:
    """Return True if the argument is a string"""
    return isinstance(s, str)


def checkFiles(lst: str | list[str], cache: int = 1, verbose: int = 0) -> bool:
    """Check whether a file or list of files exists

    Args:
        lst: file or list of files
        cache: 0 (always return False), 1 (check), -1 (always return True)
        verbose: verbosity level
    Returns:
        True if all files exist, False if one or more of the files do not exist
    """
    if cache == -1:
        return True
    if cache == 0:
        return False

    if isinstance(lst, str):
        lst = [lst]
    for f in lst:
        if not os.path.exists(f):
            if verbose:
                print(f"checkFiles: file {f} does not exist")
            return False
    return True


def test_checkFiles():
    def touch(fname):
        if os.path.exists(fname):
            os.utime(fname, None)
        else:
            open(fname, "a").close()

    lst = [tempfile.mktemp()]  # ty: ignore
    r = checkFiles(lst, cache=1, verbose=1)
    assert r is False
    touch(lst[0])
    r = checkFiles(lst, cache=1, verbose=1)
    assert r is True


def checkFilesOA(lst: str | list[str], cache: int = 1, verbose: int = 0) -> bool:
    """Check whether a file or list of files exists

    For array files also the .gz extension is checked

    Args:
        lst: file or list of files
        cache: 0 (always return False), 1 (check), -1 (always return True)
        verbose: verbosity level
    Returns:
        True if all files exist, False if one or more of the files do not exist
    """
    if verbose >= 2:
        print(f"checkFilesOA: cache {cache}")
    if cache == -1:
        return True
    if cache == 0:
        return False

    if isinstance(lst, str):
        lst = [lst]
    c = True
    for f in lst:
        r = checkArrayFile(f, cache=True)
        if not r:
            if verbose:
                print(f"checkFiles: file {f} does not exist")
            c = False
            break
    return c


def randomizearrayfile(input_filename: str, output_filename: str, verbose: int = 1) -> None:
    """Randomize a file with orthogonal arrays

    Each array is transformed with a random transformation

    Args:
        input_filename: input file
        output_filename: output file
        verbose: verbosity level
    """
    lst = oapackage.readarrayfile(input_filename)
    rlst = oapackage.oalib.arraylist_t()
    for ii, al in enumerate(lst):
        adata = oalib.arraylink2arraydata(al)
        trans = oalib.array_transformation_t(adata)
        if verbose >= 2:
            print("randomizing array %d\n" % ii)
        trans.randomize()
        alr = trans.apply(al)
        rlst.push_back(alr)
    oapackage.writearrayfile(output_filename, rlst)


def nArrayFile(filename: str, verbose: int = 1) -> int:
    """Return number of arrays in file

    Args:
        filename: name of array file
        verbose: not used
    Returns:
        Number of arrays in the file, or -1 if the file could not be opened
    """
    af = oalib.arrayfile_t(filename, 0)
    n = af.narrays
    af.closefile()
    return n


def selectArraysInFile(infile: str, outfile: str, idx, afmode=oalib.ATEXT, verbose: int = 1, cache: int = 1) -> None:
    """Select arrays in a file by indices

    Args:
        infile: file with designs
        outfile: output file with designs
        idx (list of int): indices of the designs to select
        afmode: format of the output file
        verbose: verbosity level
        cache: 0 (always generate the output file), 1 (skip if the output file exists), -1 (never generate)
    """
    if not checkFiles(outfile, cache=cache):
        gidxint = oalib.intVector([int(x) for x in idx])
        sols = oalib.arraylist_t()
        oalib.selectArrays(infile, gidxint, sols, 0)
        af = oalib.arrayfile_t(infile, 1)
        nrows, ncols = af.nrows, af.ncols
        af.closefile()
        _ = oalib.writearrayfile(outfile, sols, afmode, nrows, ncols)
        if verbose >= 2:
            print("selectArrays: write array file %s in mode %d" % (outfile, afmode))
    elif verbose >= 2:
        print(f"output file {outfile} already exists")


@warnings.deprecated("selectArrays is deprecated, use selectArraysInFile instead")
def selectArrays(*args, **kwargs) -> None:
    """Deprecated alias of :func:`selectArraysInFile`"""
    return selectArraysInFile(*args, **kwargs)


def floatformat(number: float, mind: int = 2, maxd: int = 4) -> str:
    """Format a floating point number into a string

    Args:
        number: number to format
        mind: number of decimals to use if the number can be represented exactly with this number of decimals
        maxd: number of significant digits to use otherwise
    Returns:
        Formatted number
    """
    rounded = int(number * (10**mind)) / float(10**mind)
    if number == rounded:
        return ("%%.0%df" % mind) % number
    return ("%%.0%dg" % maxd) % number


def safemin(data, default=0):
    """Return minimum of array with default value for empty array

    Args:
        data (array or list): data to return the minimum
        default (obj): default value
    Returns:
        object: minimum value in the array or the default value

    """
    if isinstance(data, list):
        if len(data) == 0:
            minimum_value = default
        else:
            minimum_value = min(data)
        return minimum_value
    if data.size == 0:
        minimum_value = default
    else:
        minimum_value = data.min()
    return minimum_value


def safemax(data, default=0):
    """Return maximum of array with default value for empty array

    Args:
        data (array or list ): data to return the maximum
        default (obj): default value
    Returns:
        object: maximum value in the array or the default value
    """

    if isinstance(data, list):
        if len(data) == 0:
            maximum_value = default
        else:
            maximum_value = max(data)
        return maximum_value
    if data.size == 0:
        maximum_value = default
    else:
        maximum_value = data.max()
    return maximum_value


def mkdirc(directory_name: str) -> str:
    """Create directory if it does not exist yet

    Args:
        directory_name: directory to create
    Returns:
        The name of the directory
    """
    if not os.path.exists(directory_name):
        os.mkdir(directory_name)
    return directory_name


def parseProcessingTime(logfile: str, verbose: int = 0) -> float:
    """Parse a log file to calculate the processing time

    Args:
        logfile: log file generated by one of the command line tools
        verbose: verbosity level
    Returns:
        Processing time in seconds, or -1 if the time could not be determined
    """

    fileinput.close()
    tstart = None
    tend = None
    dtr = None
    dtt: float
    try:
        for line in fileinput.input([logfile]):
            if line.startswith("#time") and verbose >= 1:
                print(f"parseProcessingTime: line: {line}", end="")
            if line.startswith("#time start:"):
                tstart = dateutil.parser.parse(line[13:])
                if verbose >= 2:
                    print(f"parseProcessingTime: tstart: {tstart}")
            elif line.startswith("#time end:"):
                tend = dateutil.parser.parse(line[10:])
                if verbose >= 2:
                    print(f"parseProcessingTime: tend: {tend}")
            elif line.startswith("#time total:"):
                dtr = float(line[13:][:-5])
                if verbose >= 2:
                    print(f"parseProcessingTime: total: {dtr}")
        if tstart is not None and tend is not None:
            dt = tend - tstart
            dtt = dt.total_seconds()
        else:
            dtt = -1
    except Exception:
        if verbose:
            print(f"error processing log {logfile}")
            traceback.print_exc(file=sys.stdout)
        dtt = -1
    if dtr is not None and abs(dtr - dtt) > 10:
        print(f"parseProcessingTime: warning difference in reported times {dtt:.1f} dtr {dtr:.1f} [s]")
    return dtt


def series2htmlstr(ad, html: int = 1, case: int = 0) -> str:
    """Convert arraydata_t to html formatted string

    Args:
        ad (arraydata_t): specification of the array class
        html: If nonzero, generate HTML, otherwise plain text
        case: If zero, the exponent of the last factor level is replaced by the letter a
    Returns:
        String describing the array class
    """
    s = list(ad.factor_levels())
    p = -1
    levels = []
    counts: list[int] = []
    for level in s:
        if level != p:
            p = level
            levels.append(p)
            counts.append(1)
        else:
            counts[-1] += 1
    bb = [str(count) for count in counts]
    if case == 0 and counts[-1] > 1:
        bb[-1] = "a"
    hstr = f"OA({ad.N}; {ad.strength}; "
    for level, b in zip(levels, bb):
        if html:
            hstr += f"{level}<sup>{b}</sup>"
        else:
            hstr += f"{level}^{b}"
    hstr += ")"
    return hstr


def gwlp2str(gmadata, t: int | None = None, sformat: str | None = None, jstr: str = ",") -> str:
    """Convert GWLP value to string format

    Args:
        gmadata (None, array, list or tuple): generalized wordlength pattern
        t: If not None, the strength of the array. The first t+1 values are then skipped
        sformat: If not None, the format specifier for the values
        jstr: separator between the values
    Returns:
        Formatted generalized wordlength pattern
    """
    if gmadata is None:
        return "-"
    if not isinstance(gmadata, tuple):
        if not isinstance(gmadata, list):
            gmadata[gmadata < 0] = 0
        if not (np.abs(gmadata[0] - 1) < 1e-12 and np.abs(gmadata[1]) < 1e-12):
            warnings.warn("data does not represent GWPL data", UserWarning)
            return ""
    bgma = np.around(gmadata, decimals=12)
    if t is not None:
        bgma = bgma[(t + 1) :]
    if sformat is None:
        gstr = jstr.join([floatformat(v, mind=2, maxd=4) for v in bgma])
    else:
        gstr = jstr.join([sformat % v for v in bgma])
    return gstr


def selectJ(sols0, jj: int = 5, jresults=None, verbose: int = 1):
    """Select only arrays with J-characteristics non-zero

    We assume the designs are in even-odd ordering (i.e. only check the J value of first columns)

    Args:
        sols0 (list): list of arrays
        jj: number of columns to use for the J-characteristics
        jresults (None or list): If not None, the precalculated J-characteristics of the arrays
        verbose: verbosity level
    Returns:
        arraylist_t: the selected arrays, sorted by J-characteristic
    """
    if jresults is None:
        jresults = oalib.analyseArrays(sols0, verbose, jj)

    solseo = oalib.arraylist_t()
    v = [js.values[0] for js in jresults]

    si = [i for (i, j) in sorted(enumerate(v), key=operator.itemgetter(1))]
    for idx in si:
        if v[idx] > 0:
            solseo.append(sols0[idx])
    if verbose:
        print(f"selectJ: kept {solseo.size()}/{len(sols0)} solutions")
    return solseo


def test_selectJ():
    al = oapackage.exampleArray(12, 1)
    sols0 = [al]
    r = selectJ(sols0)
    assert len(r) == 0


def extendSingleArray(A, adata, t: int = 3, verbose: int = 1):
    """Extend a single orthogonal array with one column

    Args:
        A (array_link): array to extend
        adata (arraydata_t): specification of the array class of the extensions
        t: not used, the strength is taken from adata
        verbose: not used
    Returns:
        arraylist_t: list of extensions of the array
    """
    oaoptions = oalib.OAextend()
    oaoptions.setAlgorithmAuto(adata)
    sols0 = oalib.arraylist_t()
    solsx = oalib.arraylist_t()
    sols0.push_back(A)
    k = A.n_columns
    n = oalib.extend_arraylist(sols0, adata, oaoptions, k, solsx)
    assert n >= len(solsx)
    sys.stdout.flush()
    return solsx


def runExtend(
    N: int,
    k: int,
    t: int = 3,
    l: int | list[int] = 2,  # noqa: E741
    verbose: int = 1,
    initsols=None,
    nums: list[int] | None = None,
    algorithm=None,
):
    """Run extension algorithm and return arrays

    Args:
      N: number of rows
      k: number of columns to extend to
      t: strength of the arrays
      l: factor levels of the designs. If the list is shorter than k, the last value is repeated
      verbose: verbosity level
      initsols (None or list): list of arrays to extend, None to start with root
      nums: If not None, the number of arrays generated for each number of columns is appended to this list
      algorithm: algorithm to use for the extension. If None, the algorithm is selected automatically

    Returns:
        list: list of generated designs

    Example:
       >>> import oapackage
       >>> designs = oapackage.oahelper.runExtend(16, 5, 3, verbose=0)
    """
    if verbose:
        print(f"runExtend: N={N}, k={k}, t={t}")
    if isinstance(l, list):
        ll = l
    else:
        ll = [l]
    ll = ll + [ll[-1]] * (k - len(ll))
    s = oalib.intVector(ll)
    adata = oalib.arraydata_t(s, N, t, k)
    al = oalib.array_link(adata.N, adata.strength, 1)
    al.create_root(adata)
    if initsols is None:
        sols0 = oalib.arraylist_t()
        sols0.append(al)
        tstart = t
    else:
        sols0 = initsols
        tstart = sols0[0].n_columns

    oaoptions = oalib.OAextend()
    if algorithm is None:
        oaoptions.setAlgorithmAuto(adata)
    else:
        oaoptions.setAlgorithm(algorithm, adata)
    solsx = sols0
    for ii in range(tstart, k):
        solsx = oalib.arraylist_t()
        oalib.extend_arraylist(sols0, adata, oaoptions, ii, solsx)
        if verbose >= 2:
            print(f" ii {ii}: {solsx.size()}")
        sols0 = solsx
        if nums is not None:
            nums.append(solsx.size())
        sys.stdout.flush()
    return solsx


def compressOAfile(afile: str, decompress: bool = False, verbose: int = 1) -> bool:
    """Compress an OA array file

    Only binary array files are compressed, and only on Linux.

    Args:
        afile: array file to compress
        decompress: If True then decompress (not implemented)
        verbose: verbosity level
    Returns:
        True if the file was compressed
    """
    af = oalib.arrayfile_t(afile, 0)
    if decompress:
        raise NotImplementedError("decompressing file not implemented")

    if verbose >= 2:
        print(f"file {afile}: binary {af.isbinary()}")
    if sys.platform != "linux":
        if verbose:
            print(f"compressOAfile: not compressing file {afile} (platform not supported)")
        return False
    if af.isbinary() and not af.iscompressed:
        if verbose:
            print(f"compressOAfile: compressing file {afile}")
        r = subprocess.run(["gzip", "-f", afile], check=False).returncode
        if r != 0:
            print(f"compressOAfile: error compressing file {afile}")
        return True
    if not af.isbinary():
        if verbose:
            print(f"compressOAfile: not compressing file {afile} (file is in text mode)")
    elif verbose:
        print(f"compressOAfile: not compressing file {afile} (file {af.filename} is compressed)")
    return False


def argsort(seq) -> list[int]:
    """Stable version of argsort

    Args:
        seq (sequence): values to sort
    Returns:
        Indices that sort the sequence
    """
    # http://stackoverflow.com/questions/3382352/equivalent-of-numpy-argsort-in-basic-python/3382369#3382369
    return sorted(range(len(seq)), key=seq.__getitem__)


@deprecated
def jseq(xx, comb):
    """Return the sequence of J-values of a two-level array for a combination of columns

    Args:
        xx (array): two-level array with elements 0 and 1
        comb (list): indices of the columns
    Returns:
        array: for each row the product of the selected columns in -1, +1 notation
    """
    pp = functools.reduce(lambda y, i: xx[:, i] + y, comb, 0)
    jseq = 1 - 2 * np.mod(pp, 2)
    return jseq


def sortrows(x: np.ndarray) -> np.ndarray:
    """Sort rows of an array, return indices

    The array is sorted low to high with the first column as the major column.

    Args:
        x: array to sort
    Returns:
        Indices of rows of sorted array
    """
    if len(x.shape) == 1:
        sind = np.argsort(x)
        return sind
    nn = x.shape[1]
    dt = [("x%d" % xx, "f8") for xx in range(nn)]
    if x.size == 0:
        sind = np.array([])
        return sind
    v = [tuple(x[kk, :]) for kk in range(x.shape[0])]
    w = np.array(v, dtype=dt)
    sind = np.argsort(w)
    return sind


def sortcols(array: np.ndarray) -> np.ndarray:
    """Sort columns of an array, return indices

    The array is sorted low to high with the first row as the major row.

    Args:
        array: array to sort
    Returns:
        Indices of columns of sorted array
    """
    sind = sortrows(array.transpose())
    return sind


# %%


def testHtml(html_code: str | None = None) -> None:
    """Test a short snippet of HTML by opening it in a webbrowser

    Args:
        html_code: HTML to show. If None, do nothing
    """
    if html_code is None:
        return
    page = markup.page()
    page.init()
    page.body()
    page.add(html_code)
    page.body.close()
    _, f = tempfile.mkstemp(".html")
    with open(f, "w") as fname:
        fname.write(str(page))
        fname.close()
        webbrowser.open(fname.name)


def designStandardError(al) -> tuple[float, np.ndarray, np.ndarray]:
    """Return standard errors for a design

    The standard errors are calculated for the model with intercept, main effects and two-factor interactions.

    Args:
      al (array_link): design

    Returns:
        Standard error of the intercept, sorted standard errors of the main effects and sorted standard errors
        of the two-factor interactions
    """

    X = np.array(al.getModelMatrix(2))
    k = al.n_columns

    # The pseudo-inverse equals the inverse for full-rank designs. For rank-deficient designs the inverse is
    # numerically meaningless and platform dependent (NaN with Apple's Accelerate LAPACK).
    M = np.linalg.pinv(X.transpose().dot(X))

    mm = np.array(M.diagonal()).flatten()

    m1 = mm[1 : (1 + k)].flatten()
    m1 = m1[np.argsort(m1)]
    m2 = mm[(1 + k) :]
    m2 = m2[np.argsort(m2)]
    m0 = mm[0]
    return float(np.sqrt(m0)), np.sqrt(m1), np.sqrt(m2)


# %%
def DefficiencyBound(D: float, k: int, k2: int) -> float:
    """Calculate the D-efficiency bound of an array extension

    Args:
        D: D-efficiency of the design
        k: numbers of columns
        k2: numbers of columns in extension

    Returns:
        Bound on the D-efficiency of extensions of a design with k columns to k2 columns

    """
    m = 1.0 + k + k * (k - 1) / 2
    m2 = 1.0 + k2 + k2 * (k2 - 1) / 2
    Dbound = D ** (m / m2)
    return Dbound


# %% Misc


def setWindowRectangle(x, y=None, w=None, h=None, mngr=None, be=None) -> None:
    """Position the current Matplotlib figure at the specified position

    For backends without a window (e.g. agg or the inline backend) nothing is done.

    Args:
        x (int or list): x position of the window, or a list with x, y, width and height
        y (int or None): y position of the window
        w (int or None): width of the window
        h (int or None): height of the window
        mngr: matplotlib figure manager. If None, use the manager of the current figure
        be: not used, the type of window is detected automatically
    """
    _, plt = _matplotlib()
    if y is None:
        x, y, w, h = x[0], x[1], x[2], x[3]
    if mngr is None:
        mngr = plt.get_current_fig_manager()
    _set_window_geometry(mngr.canvas.manager, x, y, w, h)


def makearraylink(array):
    """Convert array to array_link object

    Args:
        array (numpy array or array_link): array to convert
    Returns:
        array_link
    """
    if isinstance(array, np.ndarray):
        array = oapackage.create_array_link(array)
    return array


def formatC(al, wrap: bool = True) -> str:
    """Format array for inclusion in C code

    Args:
        array: Array to be converted to C code representation
        wrap: If True, then add code to create a variable
    Returns:
        Formatted string
    """
    A = np.array(al).T.flatten().tolist()
    s = ",".join(["%d" % x for x in A])
    if wrap:
        s = "\tarray_link array ( %d,%d, 0 );\n\tint array_data_tmp[] = {" % (al.n_rows, al.n_columns) + s + "};"
        s += "\tarray.setarraydata(array_data_tmp, array.n_rows * array.n_columns);\n"
    return s


def create_pareto_element(values, pareto=None):
    """Create a vector of mvalue_t elements

    Args:
        values (list): list with tuples or arrays
        pareto (object or None): Pareto object for which to create the element. If None, a ParetoDoubleLong is used
    Returns:
        object: Pareto element
    """
    if pareto is None:
        pareto = oalib.ParetoDoubleLong()
    if isinstance(pareto, oalib.ParetoMultiLongLong):
        vector_pareto = oalib.mvalueVector()
        for v in values:
            if isinstance(v, (int)):
                # convert to list type
                v = [v]
            if not isinstance(v, (list, tuple)):
                raise Exception(
                    f"creating Pareto element for Pareto object of type {type(pareto)} "
                    f"and input of type {type(v)} not supported"
                )
            vec = oalib.mvalue_t_long(list(v))
            vector_pareto.push_back(vec)
    elif isinstance(pareto, oalib.ParetoMultiDoubleLong):
        vector_pareto = oalib.vector_mvalue_t_double()
        for v in values:
            if isinstance(v, (int, float)):
                # convert to list type
                v = [float(v)]
            if not isinstance(v, (list, tuple)):
                raise Exception(
                    f"creating Pareto element for Pareto object of type {type(pareto)} "
                    f"and input of type {type(v)} not supported"
                )

            vec = oalib.mvalue_t_double(list(v))
            vector_pareto.push_back(vec)
    elif isinstance(pareto, oalib.ParetoDoubleLong):
        if not isinstance(values, (list, tuple, np.ndarray)):
            raise Exception(f"cannot handle input of type {type(values)}")
        vector_pareto = values
    else:
        raise Exception(
            f"creating Pareto element for Pareto object of type {type(pareto)} "
            f"and input of type {type(values)} not supported"
        )
    return vector_pareto
