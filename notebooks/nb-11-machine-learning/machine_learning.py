# /// script
# requires-python = ">=3.14"
# dependencies = [
#     "marimo>=0.24.0",
#     "matplotlib",
#     "numpy",
#     "scikit-learn",
# ]
# ///

import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")

with app.setup:
    # These imports are available to every cell and function in the notebook
    import math

    import matplotlib.pyplot as plt
    import numpy as np
    from sklearn.model_selection import train_test_split
    from sklearn.neural_network import MLPClassifier

    # The four DNA bases
    BASES = "ACGT"

    # Where to find the data we use
    SPLICE_DATA_URL = (
        "https://raw.githubusercontent.com/phyletica/intro-to-comp-bio/"
        + "refs/heads/main/notebooks/data/splice.data"
    )
    HBB_FASTA_URL = (
        "https://raw.githubusercontent.com/phyletica/intro-to-comp-bio/"
        + "refs/heads/main/notebooks/data/HBB.fasta"
    )

    # Each window of DNA has 60 bases: 30 before the junction and 30 after it
    WINDOW_LENGTH = 60
    # The position of each base in a window, relative to the junction (there is
    # no position 0)
    POSITION_LABELS = [str(i) for i in range(-30, 0)] + [
        "+" + str(i) for i in range(1, 31)
    ]
    # The names of the three classes of windows
    CLASS_NAMES = {
        "EI": "Donor (exon → intron)",
        "IE": "Acceptor (intron → exon)",
        "N": "Neither",
    }
    # The random seed we use to split the data into training and test sets
    SPLIT_SEED = 5

    # The HBB gene in HBB.fasta has 30 extra bases on each side
    FLANK = 30
    # The exons of HBB (start and end, Python-style, in positions of the gene)
    HBB_EXONS = [(0, 142), (272, 495), (1345, 1608)]
    # Where the GTs of the two real donors, and the AGs of the two real
    # acceptors, start in the gene
    HBB_DONOR_GTS = [142, 495]
    HBB_ACCEPTOR_AGS = [270, 1343]


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Machine learning: What makes a splice site?

    **BIOL 5/6800 — Introduction to Computational Biology**

    ### <font color=red> Add your name </font>

    Double-click this cell and add your name below.

    **Name**: Your name here
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Learning from examples

    In the last exercise, we found CpG islands with a hidden Markov model, and we
    ended with a question about splice sites.
    Genes are interrupted by ***introns***, and the most important clues that gene
    finders use are the ***splice sites*** at the edges of introns.
    Every intron (well, almost every intron) starts with **GT** and ends with
    **AG**, but GT and AG are everywhere in a genome.
    So, what makes a real splice site?

    In this exercise, instead of writing rules ourselves, we'll let the computer
    **learn** what a splice site looks like from thousands of examples.
    This is called ***machine learning***.
    More specifically, we will use ***supervised learning***: We give the
    computer examples that are already ***labeled*** (this window of DNA is a
    splice site; this one isn't), and it learns a ***model*** that can predict
    the labels of new (unlabeled) examples.

    Here's our plan:

    1.  Look at the **data**, and clean it
    2.  Build **baselines**: simple ways of predicting the labels that any model
        worth its salt should beat
    3.  Turn DNA into **numbers**, and build a ***neuron*** by hand
    4.  **Train** ***neural networks*** of different sizes, and test them on data
        they've never seen
    5.  Open the "black box" to see **what the networks learned**
    6.  **Scan** a real human gene for splice sites
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Part 1: Splice sites and the data

    When a gene is transcribed, the whole gene, introns and all, is copied into
    RNA.
    Then the ***spliceosome*** cuts out the introns and joins the exons
    together.
    The edges of each intron are the ***splice sites***:

    -   The ***donor*** site is where an intron starts (the junction from **exon
        to intron**, or "EI")
    -   The ***acceptor*** site is where an intron ends (the junction from **intron
        to exon**, or "IE")

    Our data are 3,190 windows of 60 bases of primate DNA, collected from GenBank
    around 1990 by Noordewier, Towell, and Shavlik (1991), who used them to train
    some of the first neural networks for DNA.
    Each window has one of three labels:

    -   `EI`: The middle of the window is a **donor** site
    -   `IE`: The middle of the window is an **acceptor** site
    -   `N`: The middle of the window is **neither**

    In each window, the junction is between the 30th and 31st bases, so the
    window has 30 bases before the junction (positions -30 to -1) and 30 bases
    after it (positions +1 to +30).
    In Python, window positions -30 to -1 are indices 0 to 29, and window positions
    +1 to +30 are indices 30 to 59.

    The next cell downloads the windows, and stores them in a list of tuples, each
    with a label and a sequence, like this: `("EI", "CCAGCTGCAT...")`.
    **You do not need to edit the next two cells.**
    """)


@app.function
def read_splice_data_url(url):
    """Download the splice-junction data, and return a list of windows.

    Each line of the file has a label, the name of the GenBank sequence the window
    is from, and the 60 bases of the window, separated by commas (and some
    spaces).

    Returns:
        list[tuple[str, str]]: The label and sequence of each window.
    """
    import urllib.request

    with urllib.request.urlopen(url) as response:
        text = response.read().decode("utf-8")
    windows = []
    for line in text.splitlines():
        if not line.strip():
            continue
        label, name, sequence = [field.strip() for field in line.split(",")]
        windows.append((label, sequence.upper()))
    return windows


@app.cell
def _(mo):
    raw_windows = read_splice_data_url(SPLICE_DATA_URL)

    _first_label, _first_sequence = raw_windows[0]
    mo.md(
        f"""
    We downloaded {len(raw_windows):,} windows.
    The first one is labeled `{_first_label}`:

    `{_first_sequence}`
    """
    )
    return (raw_windows,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 1: Cleaning the data </font>

    Real data are messy, and these data have two problems:

    1.  A few windows have letters other than A, C, G, and T.
        These are ***ambiguity codes***, like `N` (any base) or `R` (A or G), for
        bases that the sequencing couldn't pin down.
        For simplicity, we'll drop these windows.
    2.  Some windows are **exact duplicates** of other windows.
        Soon, we'll split our windows into a set we **train** our models on and a
        set we **test** them on.
        If a window is in both sets, a model can get it right just by
        **memorizing** it, which makes the model look better than it really is.
        This is called ***data leakage***, and it is one of the most common
        mistakes in machine learning.
        We'll keep only the first copy of each sequence.

    Complete the `clean_windows` function below.
    A recipe:

    1.  Loop over the windows: `for label, sequence in windows:`
    2.  If the sequence has any character that is not in `BASES`, skip it (use
        `continue` to skip to the next window)
    3.  If the sequence is already in the `seen` set, skip it
        -   We check **only** the sequence, not the label, because the network
            only ever sees the sequence: two windows with the same bases are the
            same example, whatever their labels say.
    4.  Otherwise, append the window (`(label, sequence)`) to `clean` and add the
        sequence to `seen`

    /// tip
    A ***set*** is like a list, but it can't hold duplicates, and checking whether
    something is in a set (`sequence in seen`) is very fast, even for a big set.
    You add something to a set with `seen.add(sequence)`.

    To check if a sequence has any character that is not in `BASES`, you can loop
    over its characters, or use `any(base not in BASES for base in sequence)`,
    which is `True` if at least one character is not in `BASES`.
    ///
    """)


@app.function
def clean_windows(windows):
    """Drop windows with letters other than A, C, G, and T, and duplicate windows.

    Args:
        windows (list[tuple[str, str]]): The label and sequence of each window.

    Returns:
        list[tuple[str, str]]: The windows that only have A, C, G, and T, keeping
            only the first window with each sequence, in their original order.

    Examples:
        >>> clean_windows([("EI", "ACGT"), ("N", "ACNT"), ("IE", "ACGT")])
        [('EI', 'ACGT')]
    """
    seen = set()
    clean = []
    # Add your code here!
    return clean


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    clean_windows_works = True
    _failures = []
    _cases = [
        ([], []),
        ([("EI", "ACGT")], [("EI", "ACGT")]),
        ([("EI", "ACGT"), ("N", "ACNT"), ("IE", "ACGT")], [("EI", "ACGT")]),
        ([("N", "GGGG"), ("EI", "ACGT"), ("N", "GGGG"), ("IE", "TTRA"),
          ("IE", "TTAA")],
         [("N", "GGGG"), ("EI", "ACGT"), ("IE", "TTAA")]),
        ([("N", "NACG"), ("N", "ACGD"), ("EI", "SAAA")], []),
    ]
    for _windows, _expected in _cases:
        try:
            _result = clean_windows(list(_windows))
            _ok = _result == _expected
        except Exception as _error:
            _result = f"an error ({type(_error).__name__}: {_error})"
            _ok = False
        if not _ok:
            _failures.append(f"  {_windows!r}: expected {_expected!r}, got {_result!r}")

    clean_windows_works = len(_failures) == 0
    if clean_windows_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, clean_windows failed these cases:\n" + "\n".join(_failures))
    return (clean_windows_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## The clean data

    The next cell uses your `clean_windows` function on our windows, and counts
    the windows of each class before and after cleaning.
    It stores the clean sequences and their labels in two lists, `sequences` and
    `labels`, which we'll use for the rest of the exercise.
    **You do not need to edit the next cell.**
    """)


@app.cell
def _(clean_windows_works, mo, raw_windows):
    if clean_windows_works:
        _clean = clean_windows(raw_windows)
        sequences = [_sequence for _label, _sequence in _clean]
        labels = [_label for _label, _sequence in _clean]
        _rows = []
        for _label in CLASS_NAMES:
            _before = sum(1 for _l, _s in raw_windows if _l == _label)
            _after = labels.count(_label)
            _rows.append(f"| `{_label}`: {CLASS_NAMES[_label]} | {_before:,} | "
                         + f"{_after:,} |")
        _output = mo.md(
            "| Class | Before cleaning | After cleaning |\n|:--|--:|--:|\n"
            + "\n".join(_rows)
            + f"\n| **Total** | **{len(raw_windows):,}** | **{len(sequences):,}** |"
        )
    else:
        sequences, labels = None, None
        _output = mo.md("***Waiting — Get your `clean_windows` function working "
                        + "first.***")
    _output
    return labels, sequences


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    /// note
    One sequence appears twice with **different** labels: the same position in the
    same gene (*CYP2E1*) is labeled both `IE` and `N`.
    Both labels can't be right, and this window has a stretch rich in C and T,
    followed by CAG at window positions -3 to -1, just like an acceptor, so `IE` is
    probably correct.
    Our `clean_windows` function keeps the first copy, which happens to be the `IE`
    one.
    Labels in real data sets are sometimes wrong, and with thousands of examples
    it's hard to check them all.
    ///

    ## What do splice sites look like?

    Before we do any machine learning, let's look at the data ourselves.
    The next cells plot, for each class of windows, how often each base occurs at
    each position.
    Each column is a position in the window, and each row is a base; the darker
    the square, the more often that base is at that position.
    The dashed line marks the junction.
    **You do not need to edit the next three cells.**
    """)


@app.function
def plot_base_frequencies(sequences, labels):
    """Plot the frequency of each base at each position, for each class.

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    figure, all_axes = plt.subplots(3, 1, figsize = (11, 6.6), sharex = True)
    for axes, label in zip(all_axes, CLASS_NAMES):
        class_sequences = [s for s, l in zip(sequences, labels) if l == label]
        frequencies = np.zeros((4, WINDOW_LENGTH))
        for sequence in class_sequences:
            for i, base in enumerate(sequence):
                frequencies[BASES.index(base), i] += 1
        frequencies /= len(class_sequences)
        image = axes.imshow(frequencies, cmap = "Blues", vmin = 0, vmax = 1,
                            aspect = "auto")
        axes.axvline(29.5, color = "darkorange", linestyle = "--", linewidth = 2)
        axes.set_yticks(range(4), list(BASES))
        axes.set_title(f"{label}: {CLASS_NAMES[label]} ({len(class_sequences):,} "
                       + "windows)", fontsize = 11)
    all_axes[-1].set_xticks(range(WINDOW_LENGTH), POSITION_LABELS, rotation = 90,
                            fontsize = 8)
    all_axes[-1].set_xlabel("Position (relative to the junction)")
    figure.colorbar(image, ax = all_axes, label = "Frequency", shrink = 0.6)
    return figure


@app.cell
def _(labels, mo, sequences):
    mo.stop(
        sequences is None,
        mo.md("***Waiting — Get your `clean_windows` function working first.***"),
    )

    plot_base_frequencies(sequences, labels)


@app.cell
def _(labels, mo, sequences):
    mo.stop(
        sequences is None,
        mo.md("***Waiting — Get your `clean_windows` function working first.***"),
    )

    _rows = []
    for _label in CLASS_NAMES:
        _class = [_s for _s, _l in zip(sequences, labels) if _l == _label]
        _gt = sum(1 for _s in _class if _s[30:32] == "GT") / len(_class)
        _ag = sum(1 for _s in _class if _s[28:30] == "AG") / len(_class)
        _rows.append(f"| `{_label}`: {CLASS_NAMES[_label]} | {_gt:.3f} | {_ag:.3f} |")
    mo.md(
        "| Class | Fraction with GT at +1, +2 | Fraction with AG at -2, -1 |\n"
        + "|:--|--:|--:|\n" + "\n".join(_rows)
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 2: What makes a splice site? </font>

    Double-click this cell and answer the questions below.

    1.  **Look at the donor windows (`EI`). Which bases are almost always at
        positions +1 and +2, right after the junction? Do you see a preference for
        particular bases at any other positions near the junction?**

        **Answer**:

    2.  **Now look at the acceptor windows (`IE`). Which bases are almost always at
        positions -2 and -1, right before the junction? What do you notice about
        the 10 to 20 bases before them?**

        **Answer**:

    3.  **About 6% of the windows that contain neither a donor nor an acceptor site
        (`N`) have GT at +1 and +2. If the bases of DNA were random, and each base
        had a probability of 1/4, what fraction of windows would you expect to have
        GT at +1 and +2 by chance?
        What does this tell you about how many GTs there will be in a real gene
        that are not splice sites?**

        **Answer**:
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Part 2: Training data, test data, and baselines

    To find out how well a model will predict the labels of **new** windows, we
    need to test it on windows it never saw during training.
    So, before we build any models, we randomly split our windows into two sets:

    -   A ***training set*** (75% of the windows), which our models learn from
    -   A ***test set*** (25% of the windows), which we "lock away", and only use to
        check how well our models perform

    You saw this idea in the last exercise, when we trained our CpG island HMM on
    the first million bases and tested it on the second million.

    The next cell splits the windows with the `train_test_split` function from
    ***scikit-learn***, a popular Python library for machine learning.
    The `stratify = labels` option makes sure each set has the same proportions of
    `EI`, `IE`, and `N` windows, and `random_state` sets the random seed, so we
    all get the same split.
    **You do not need to edit the next cell.**
    """)


@app.cell
def _(labels, mo, sequences):
    if sequences is not None:
        train_sequences, test_sequences, train_labels, test_labels = (
            train_test_split(sequences, labels, test_size = 0.25,
                             stratify = labels, random_state = SPLIT_SEED)
        )
        _output = mo.md(
            "| | Training set | Test set |\n|:--|--:|--:|\n"
            + "\n".join(
                f"| `{_label}` | {train_labels.count(_label):,} | "
                + f"{test_labels.count(_label):,} |"
                for _label in CLASS_NAMES
            )
            + f"\n| **Total** | **{len(train_labels):,}** | "
            + f"**{len(test_labels):,}** |"
        )
    else:
        train_sequences, test_sequences, train_labels, test_labels = (
            None, None, None, None)
        _output = mo.md("***Waiting — Get your `clean_windows` function working "
                        + "first.***")
    _output
    return test_labels, test_sequences, train_labels, train_sequences


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Baselines

    The simplest way to measure how good a model is, is its ***accuracy***: the
    fraction of windows whose label it predicts correctly.
    But an accuracy means little on its own.
    Is 60% good?
    How about 90%?
    We need ***baselines***: simple ways of predicting the labels, that any useful
    model should beat.

    Our simplest baseline is to predict that **every** window is the most
    common class, `N`.
    That takes no skill at all, but it is right for every `N` window!

    ## <font color=red> Challenge 3: A rule-based classifier </font>

    A smarter baseline uses what we just learned about splice sites.
    Complete the `rule_classifier` function below, which predicts the label of a
    window with these rules:

    1.  If the window has GT at positions +1 and +2 (indices 30 and 31), return
        `"EI"`
    2.  Otherwise, if the window has AG at positions -2 and -1 (indices 28 and 29),
        return `"IE"`
    3.  Otherwise, return `"N"`

    /// tip
    Remember that `sequence[30:32]` gives you the two characters at indices 30 and
    31.
    ///
    """)


@app.function
def rule_classifier(sequence):
    """Predict the label of a window from the bases next to its junction.

    Args:
        sequence (str): A window of 60 bases.

    Returns:
        str: "EI" if the window has GT at +1 and +2; otherwise, "IE" if it has AG
            at -2 and -1; otherwise, "N".

    Examples:
        >>> rule_classifier("A" * 30 + "GT" + "A" * 28)
        'EI'
    """
    # Add your code here!
    return "N"


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    rule_classifier_works = True
    _failures = []
    _cases = [
        ("A" * 30 + "GT" + "A" * 28, "EI"),
        ("C" * 28 + "AG" + "C" * 30, "IE"),
        ("T" * 28 + "AGGT" + "T" * 28, "EI"),
        ("A" * 60, "N"),
        ("GT" + "A" * 58, "N"),
        ("C" * 29 + "GT" + "C" * 29, "N"),
        ("C" * 29 + "AG" + "C" * 29, "N"),
        ("C" * 28 + "AG" + "GA" + "C" * 28, "IE"),
    ]
    for _sequence, _expected in _cases:
        try:
            _result = rule_classifier(_sequence)
            _ok = _result == _expected
        except Exception as _error:
            _result = f"an error ({type(_error).__name__}: {_error})"
            _ok = False
        if not _ok:
            _failures.append(f"  {_sequence}: expected {_expected!r}, got {_result!r}")

    rule_classifier_works = len(_failures) == 0
    if rule_classifier_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, rule_classifier failed these cases:\n" + "\n".join(_failures))
    return (rule_classifier_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The next cell calculates the accuracy of our two baselines on the test set.
    **You do not need to edit the next two cells.**
    """)


@app.function
def accuracy(predictions, labels):
    """Calculate the fraction of predictions that match the labels.

    Examples:
        >>> accuracy(["EI", "N", "N"], ["EI", "IE", "N"])
        0.666...
    """
    return float(np.mean(np.array(predictions) == np.array(labels)))


@app.cell
def _(mo, rule_classifier_works, test_labels, test_sequences):
    if rule_classifier_works and test_sequences is not None:
        majority_accuracy = accuracy(["N"] * len(test_labels), test_labels)
        rule_accuracy = accuracy([rule_classifier(_s) for _s in test_sequences],
                                 test_labels)
        _output = mo.md(
            f"""
    | Baseline | Accuracy on the test set |
    |:--|--:|
    | Predict `N` for every window | {majority_accuracy:.3f} |
    | Your `rule_classifier` | {rule_accuracy:.3f} |
    """
        )
    else:
        majority_accuracy, rule_accuracy = None, None
        _output = mo.md("***Waiting — Get your `clean_windows` and "
                        + "`rule_classifier` functions working first.***")
    _output
    return majority_accuracy, rule_accuracy


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Our simple rule is right almost 9 times out of 10!
    Any model we build had better beat that.

    # Part 3: From DNA to numbers to neurons

    ## One-hot encoding

    Machine learning models work with numbers, not letters, so we need to turn
    each window into numbers.
    A common way to do this is ***one-hot encoding***: Each base becomes four
    numbers, one for each of A, C, G, and T, and all four are 0 except for the one
    for that base, which is 1 (it's "hot"):

    | Base | A | C | G | T |
    |:--:|:--:|:--:|:--:|:--:|
    | <span style="color: #009E73; font-weight: bold;">A</span> | <span style="color: #009E73; font-weight: bold;">1</span> | <span style="color: #009E73; font-weight: bold;">0</span> | <span style="color: #009E73; font-weight: bold;">0</span> | <span style="color: #009E73; font-weight: bold;">0</span> |
    | <span style="color: #0072B2; font-weight: bold;">C</span> | <span style="color: #0072B2; font-weight: bold;">0</span> | <span style="color: #0072B2; font-weight: bold;">1</span> | <span style="color: #0072B2; font-weight: bold;">0</span> | <span style="color: #0072B2; font-weight: bold;">0</span> |
    | <span style="color: #E69F00; font-weight: bold;">G</span> | <span style="color: #E69F00; font-weight: bold;">0</span> | <span style="color: #E69F00; font-weight: bold;">0</span> | <span style="color: #E69F00; font-weight: bold;">1</span> | <span style="color: #E69F00; font-weight: bold;">0</span> |
    | <span style="color: #D55E00; font-weight: bold;">T</span> | <span style="color: #D55E00; font-weight: bold;">0</span> | <span style="color: #D55E00; font-weight: bold;">0</span> | <span style="color: #D55E00; font-weight: bold;">0</span> | <span style="color: #D55E00; font-weight: bold;">1</span> |

    So, a window of 60 bases becomes $60 \times 4 = 240$ numbers, each 0 or 1.
    For example,
    "<span style="color: #E69F00; font-weight: bold;">G</span><span style="color: #009E73; font-weight: bold;">A</span><span style="color: #D55E00; font-weight: bold;">T</span>"
    becomes
    <span style="color: #E69F00; font-weight: bold;">0, 0, 1, 0</span>,
    <span style="color: #009E73; font-weight: bold;">1, 0, 0, 0</span>,
    <span style="color: #D55E00; font-weight: bold;">0, 0, 0, 1</span>.

    You can think of a one-hot encoded window as a tiny black-and-white image, 4
    pixels tall (one for each base) and 60 pixels wide (one for each window
    position).
    This is just like the most famous data set in machine learning,
    ***MNIST***, which has thousands of 28 × 28 pixel images of handwritten
    digits, each labeled with the digit it shows (0–9).
    Learning to label those images is the "hello world" of machine learning; we
    are doing the same thing, but with DNA!

    ## <font color=red> Challenge 4: One-hot encoding </font>

    Complete the `one_hot` function below by replacing the
    `flattened_encoding = np.zeros(4 * len(sequence))`
    line with the following recipe:

    1.  Make a NumPy array of zeros, with one row for each base in the sequence and
        four columns: `encoding = np.zeros((len(sequence), 4))`
    2.  Loop over the positions and bases of the sequence:
        `for i, base in enumerate(sequence):`
    3.  At each position, set the column for that base to 1:
        `encoding[i, BASES.index(base)] = 1`
        (`BASES.index(base)` is 0 for A, 1 for C, 2 for G, and 3 for T)
    4.  Set `flattened_encoding` to the `encoding` array ***flattened*** into a
        single row of numbers: `encoding.flatten()`

    /// tip
    `enumerate` gives you both the index and the item of each item in a list or
    string, which saves you from having to write `sequence[i]`.
    For example,

    ```python
    for i, base in enumerate("GAT"):
        print(i, base)
    ```

    prints `0 G`, then `1 A`, then `2 T`.
    ///
    """)


@app.function
def one_hot(sequence):
    """One-hot encode a DNA sequence.

    Args:
        sequence (str): A DNA sequence (only A, C, G, and T).

    Returns:
        numpy.ndarray: 4 numbers for each base (for A, C, G, and T, in that
            order), all 0 except the one for the base, which is 1.

    Examples:
        >>> one_hot("GA")
        array([0., 0., 1., 0., 1., 0., 0., 0.])
    """
    # Replace the line below with your code!
    flattened_encoding = np.zeros(4 * len(sequence))
    return flattened_encoding


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    one_hot_works = True
    _failures = []
    _cases = [
        ("A", [1, 0, 0, 0]),
        ("T", [0, 0, 0, 1]),
        ("GA", [0, 0, 1, 0, 1, 0, 0, 0]),
        ("ACGT", [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]),
        ("CCT", [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1]),
    ]
    for _sequence, _expected in _cases:
        try:
            _result = one_hot(_sequence)
            _ok = (isinstance(_result, np.ndarray) and _result.shape == (len(_expected),)
                   and np.array_equal(_result, _expected))
            if isinstance(_result, np.ndarray):
                _shown = f"array with shape {_result.shape}: {_result.tolist()}"
            else:
                _shown = f"{_result!r} (not a NumPy array)"
        except Exception as _error:
            _shown = f"an error ({type(_error).__name__}: {_error})"
            _ok = False
        if not _ok:
            _failures.append(f"  {_sequence!r}: expected {_expected}, got {_shown}")
    try:
        _result = one_hot("ACGT" * 15)
        if not (isinstance(_result, np.ndarray) and _result.shape == (240,)
                and _result.sum() == 60):
            _failures.append("  A window of 60 bases should give an array of 240 "
                             + "numbers, with 60 ones.")
    except Exception as _error:
        _failures.append(f"  A window of 60 bases gave an error ({type(_error).__name__}: {_error})")

    one_hot_works = len(_failures) == 0
    if one_hot_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, one_hot failed these cases:\n" + "\n".join(_failures))
    return (one_hot_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The next cell shows the first donor window in the training set as an image,
    using your `one_hot` function.
    Each black square is a 1.
    **You do not need to edit the next cell.**
    """)


@app.cell
def _(mo, one_hot_works, train_labels, train_sequences):
    mo.stop(
        not one_hot_works or train_sequences is None,
        mo.md("***Waiting — Get your `clean_windows` and `one_hot` functions "
              + "working first.***"),
    )

    _sequence = train_sequences[train_labels.index("EI")]
    # Reshape the 240 numbers into 60 rows (positions) and 4 columns (bases), and
    # then flip it (transpose it), so that each row is a base
    _image = one_hot(_sequence).reshape(WINDOW_LENGTH, 4).T
    _figure, _axes = plt.subplots(figsize = (11, 1.9))
    _axes.imshow(_image, cmap = "Greys", vmin = 0, vmax = 1, aspect = "auto")
    _axes.set_yticks(range(4), list(BASES))
    _axes.set_xticks(range(WINDOW_LENGTH), list(_sequence), fontsize = 8)
    _axes.axvline(29.5, color = "darkorange", linestyle = "--", linewidth = 2)
    _axes.set_title("A donor window, one-hot encoded")
    _figure.tight_layout()
    _figure


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## A neuron

    The building block of a ***neural network*** is the ***neuron***, loosely
    inspired by the neurons in our brains.
    A neuron does two simple things:

    1.  It multiplies each input $x_i$ by a ***weight*** $w_i$, adds up the
        products, and adds a ***bias*** $b$:
        $$z = w_1 x_1 + w_2 x_2 + \cdots + w_n x_n + b$$
        A positive weight means "this input is evidence **for**," and a negative
        weight means "this input is evidence **against**."
    2.  It squashes $z$ into a number between 0 and 1 with the ***sigmoid***
        function:
        $$\text{sigmoid}(z) = \frac{1}{1 + e^{-z}}$$
        A very negative $z$ gives a number close to 0, $z = 0$ gives 0.5, and a
        very positive $z$ gives a number close to 1.
        We can read the result as the neuron's ***probability*** that the window is
        (for example) a donor.

    With one-hot encoded DNA, each input is 1 only if a particular base is at a
    particular position, so the neuron simply adds up one weight for each base in
    the window: the weight of **that base** at **that position**.
    All the other terms in the sum are zero, because they are multiplied by an input
    of zero.

    ## <font color=red> Challenge 5: A neuron </font>

    Complete the `neuron` function below by replacing the `output = 0.0` line with the
    following recipe:

    1.  Calculate `z`, the sum of each input times its weight, plus the bias
    2.  Set `output` to the sigmoid of `z`: `1 / (1 + np.exp(-z))`

    /// tip
    When `inputs` and `weights` are NumPy arrays of the same length, `inputs *
    weights` multiplies them item by item, and `np.sum(...)` adds up the result.
    So, `np.sum(inputs * weights)` is $w_1 x_1 + w_2 x_2 + \cdots + w_n x_n$.
    ///
    """)


@app.function
def neuron(inputs, weights, bias):
    """Calculate the output of one neuron with a sigmoid activation.

    Args:
        inputs (numpy.ndarray): The inputs.
        weights (numpy.ndarray): One weight for each input.
        bias (float): The bias.

    Returns:
        float: The sigmoid of the sum of each input times its weight, plus the
            bias (a number between 0 and 1).

    Examples:
        >>> neuron(np.array([1, 0, 1]), np.array([0.5, 2.0, -1.0]), 0.5)
        0.5
    """
    # Replace the line below with your code!
    output = 0.0
    return output


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    neuron_works = True
    _failures = []
    _cases = [
        (np.array([1, 0, 1]), np.array([0.5, 2.0, -1.0]), 0.5, 0.5),
        (np.array([1, 1]), np.array([1.0, 1.0]), 0.0, 1 / (1 + math.exp(-2))),
        (np.array([0, 0]), np.array([3.0, 3.0]), -1.0, 1 / (1 + math.exp(1))),
        (np.array([1, 0, 0, 1]), np.array([2.0, 5.0, 5.0, 1.5]), -0.5,
         1 / (1 + math.exp(-3))),
        (np.array([0, 1, 0, 1]), np.array([2.0, -2.0, 5.0, -1.0]), 0.0,
         1 / (1 + math.exp(3))),
    ]
    for _x, _weights, _bias, _expected in _cases:
        try:
            _result = neuron(_x, _weights, _bias)
            _ok = math.isclose(float(_result), _expected, rel_tol = 1e-9)
            _shown = f"{float(_result):.6f}"
        except Exception as _error:
            _shown = f"an error ({type(_error).__name__}: {_error})"
            _ok = False
        if not _ok:
            _failures.append(
                f"  inputs = {_x.tolist()}, weights = {_weights.tolist()}, bias = {_bias}: "
                + f"expected {_expected:.6f}, got {_shown}"
            )

    neuron_works = len(_failures) == 0
    if neuron_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, neuron failed these cases:\n" + "\n".join(_failures))
    return (neuron_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## A donor-detecting neuron, built by counting

    Where do the weights come from?
    Here's one way to set them by hand.
    For each base at each position, we count how often it occurs in the donor
    windows of the **training set**, and how often it occurs in all the other
    windows (just like we trained HMMs by counting!).
    Then we set its weight to the log of the ratio of the two frequencies:

    $$w = \log \left( \frac{\text{frequency in donors}}{\text{frequency in other
    windows}} \right)$$

    A base that is more common in donors gets a positive weight, and a base that
    is less common in donors gets a negative weight.
    For the bias, we use the log of the ratio of the number of donor windows to
    the number of other windows.
    With these weights, the neuron's **output** is the probability that a window is
    a donor, if each position of a window were independent of the others.

    Biologists have used weights like these for decades, under the name
    ***position weight matrix*** (***PWM***), to find binding sites and splice
    sites.
    **A PWM is a single neuron!**

    The next cell builds these weights and plots them as an image (red for positive,
    blue for negative).
    **You do not need to edit the next two cells.**
    """)


@app.function
def plot_weight_image(weights, title, axes = None, limit = None):
    """Plot 240 weights as a 4 x 60 image (a row per base, a column per position).

    Returns:
        matplotlib.axes.Axes: The axes.
    """
    if axes is None:
        _figure, axes = plt.subplots(figsize = (11, 1.9))
    image = np.asarray(weights).reshape(WINDOW_LENGTH, 4).T
    if limit is None:
        limit = np.abs(image).max()
    axes.imshow(image, cmap = "RdBu_r", vmin = -limit, vmax = limit,
                aspect = "auto")
    axes.axvline(29.5, color = "black", linestyle = "--", linewidth = 1)
    axes.set_yticks(range(4), list(BASES))
    axes.set_xticks(range(WINDOW_LENGTH), POSITION_LABELS, rotation = 90,
                    fontsize = 7)
    axes.set_title(title, fontsize = 11)
    return axes


@app.cell
def _(mo, one_hot_works, train_labels, train_sequences):
    if one_hot_works and train_sequences is not None:
        # Count each base at each position (starting at 1, a pseudocount)
        _donor_counts = np.ones(4 * WINDOW_LENGTH)
        _other_counts = np.ones(4 * WINDOW_LENGTH)
        for _sequence, _label in zip(train_sequences, train_labels):
            if _label == "EI":
                _donor_counts += one_hot(_sequence)
            else:
                _other_counts += one_hot(_sequence)
        # Divide the counts at each position by their total to get frequencies
        _donor_frequencies = (_donor_counts.reshape(WINDOW_LENGTH, 4)
                              / _donor_counts.reshape(WINDOW_LENGTH, 4).sum(
                                  axis = 1, keepdims = True)).flatten()
        _other_frequencies = (_other_counts.reshape(WINDOW_LENGTH, 4)
                              / _other_counts.reshape(WINDOW_LENGTH, 4).sum(
                                  axis = 1, keepdims = True)).flatten()
        pwm_weights = np.log(_donor_frequencies / _other_frequencies)

        _figure, _axes = plt.subplots(figsize = (11, 1.5))
        # The colors stop getting darker beyond -2 and 2, so we can see the
        # smaller weights
        plot_weight_image(pwm_weights,
                          "Weights of our donor-detecting neuron (a PWM)",
                          axes = _axes, limit = 2)
        _output = _figure
    else:
        pwm_weights = None
        _output = mo.md("***Waiting — Get your `clean_windows` and `one_hot` "
                        + "functions working first.***")
    _output
    return (pwm_weights,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    In the plot above,
    notice the positive weights (red) for G at +1 and T at +2, and the large
    negative weights (blue) for every other base at those two positions: A window
    without GT there is almost never a donor.
    (In the image, every weight below -2 gets the same dark blue; the real weights
    at +1 and +2 go down to about -5.)

    The next cell uses your `neuron` function (with the weights above) on every
    window in the **test set**.
    For every window, the `neuron` function will output a number between 0 and 1:
    the neuron's estimated probability that the window has a donor site.
    The cell then plots a histogram that shows the neuron's output for the donor
    windows (red) and for all the other windows (gray).
    Lastly, the cell uses a threshold of 0.5 to classify each window as "donor" or
    "not donor", and creates a table showing the accuracy of the neuron's
    classification.
    **You don't need to edit the next cell.**
    """)


@app.cell
def _(
    mo,
    neuron_works,
    pwm_weights,
    test_labels,
    test_sequences,
    train_labels,
):
    mo.stop(
        not neuron_works or pwm_weights is None,
        mo.md("***Waiting — Get your `clean_windows`, `one_hot`, and `neuron` "
              + "functions working first.***"),
    )

    # Calculate the bias we need for the `neuron` function
    _pwm_bias = math.log(train_labels.count("EI")
                         / (len(train_labels) - train_labels.count("EI")))

    # Use your neuron on every test window
    _outputs = np.array([neuron(one_hot(_s), pwm_weights, _pwm_bias)
                         for _s in test_sequences])
    _is_donor = np.array([_l == "EI" for _l in test_labels])

    _neuron_accuracy = float(np.mean((_outputs > 0.5) == _is_donor))

    _figure, _axes = plt.subplots(figsize = (11, 2.5))

    _bins = np.linspace(0, 1, 21)
    _axes.hist(_outputs[~_is_donor], bins = _bins, color = "gray", alpha = 0.7,
               label = "Other windows")
    _axes.hist(_outputs[_is_donor], bins = _bins, color = "firebrick",
               alpha = 0.7, label = "Donor windows")
    _axes.set_yscale("log")
    _axes.set_xlabel("Output of the neuron (probability of a donor)")
    _axes.set_ylabel("Number of test windows")
    _axes.legend()
    mo.vstack([
        _figure,
        mo.md(
            f"""
    | Telling donors from all other windows in the test set | Accuracy |
    |:--|--:|
    | Predict "not a donor" for every window | {1 - _is_donor.mean():.3f} |
    | Our neuron (donor if its output is more than 0.5) | {_neuron_accuracy:.3f} |
    """
        ),
    ])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    A single neuron, with weights we got by counting, already tells donors apart
    from other windows very well!

    # Part 4: Training neural networks

    ## From one neuron to a network

    A ***neural network*** connects many neurons in ***layers***.
    The ***input layer*** is our 240 numbers (4 nucleotides by 60 window positions).
    Each neuron in a ***hidden layer*** takes all the outputs of the layer
    before it as its inputs, and the final ***output layer*** has one neuron for
    each label (`EI`, `IE`, and `N`).
    The output layer turns its three outputs into three probabilities that add
    up to 1, and the network predicts the label of a window with the highest
    probability.

    Hidden layers let a network combine evidence in more complicated ways.
    For example, a hidden neuron could learn "GT at +1 and +2, **and** a G at +5,"
    which a single neuron can't express on its own.
    With **no** hidden layer, each output neuron sees the 240 inputs directly, so
    it works just like our PWM neuron experiment above.

    ## Training

    Instead of setting the weights by counting, we usually let the computer find
    them.
    ***Training*** a network starts with random weights, and then repeats these
    steps many times:

    1.  Predict the labels of the training windows
    2.  Measure how wrong the predictions are (this is called the ***loss***)
    3.  Nudge every weight a tiny bit in the direction that makes the loss
        smaller

    This is called ***gradient descent***: Imagine walking downhill in the fog,
    taking small steps in the direction that slopes down the most.
    The details take some calculus, but scikit-learn does it for us.

    ## scikit-learn

    In scikit-learn, every model is a Python ***object*** that you create and
    then ***fit*** (train) to data.
    For a neural network:

    ```python
    model = MLPClassifier(hidden_layer_sizes = (20,), alpha = 1.0,
                          max_iter = 1000, random_state = 1)
    model.fit(X, y)
    ```

    -   `X` is a 2D NumPy array, with one row (of 240 numbers) for each window,
        and `y` is the list of their labels
    -   `hidden_layer_sizes` is a ***tuple*** with the number of neurons in each
        hidden layer: `(20,)` means one hidden layer of 20 neurons, `(100, 100)`
        means two hidden layers of 100 neurons each, and `()` means no hidden
        layer at all
        (A tuple with one item needs a comma, like `(20,)`, because Python reads
        `(20)` as just the number 20.)
    -   `alpha` controls ***regularization***, which we'll get to soon
    -   `max_iter` is the most steps of training to take
    -   `random_state` sets the random seed used to choose the starting weights,
        so we get the same network every time

    "MLP" stands for ***multilayer perceptron***, an old name for this kind of
    network.
    Once a model is fit, `model.predict(X)` predicts the label of each row of `X`,
    and `model.predict_proba(X)` gives the probability of each class.

    ## <font color=red> Challenge 6: Training a network </font>

    Complete the `train_network` function below by replacing the `model = None` line
    with the following recipe:

    1.  Create an `MLPClassifier` named `model`, with `hidden_layer_sizes =
        hidden_layers`, `alpha = alpha`, `max_iter = 1000`, and `random_state = 1`
    2.  Fit it to `X` and `y`
    """)


@app.function
def train_network(X, y, hidden_layers, alpha):
    """Train a neural network with scikit-learn.

    Args:
        X (numpy.ndarray): The inputs, with one row for each example.
        y (list[str]): The label of each example.
        hidden_layers (tuple[int, ...]): The number of neurons in each hidden
            layer (use () for no hidden layer).
        alpha (float): How strongly to regularize the weights.

    Returns:
        sklearn.neural_network.MLPClassifier: The trained network (or None,
            until the function is complete).
    """
    # Replace the line below with your code!
    model = None
    return model


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    import warnings

    train_network_works = True
    _messages = []
    # An easy data set: the label is "yes" if the first input is 1
    _rng = np.random.default_rng(3)
    _X = _rng.integers(0, 2, size = (1000, 5)).astype(float)
    _y = ["yes" if _row[0] == 1 else "no" for _row in _X]
    for _hidden, _alpha in [((), 0.5), ((3,), 0.01)]:
        try:
            with warnings.catch_warnings():
                # Ignore warnings that training could have gone on longer
                warnings.simplefilter("ignore")
                _model = train_network(_X, _y, _hidden, _alpha)
            if not isinstance(_model, MLPClassifier):
                train_network_works = False
                _messages.append(
                    f"Your function should return an MLPClassifier, not {_model!r}."
                )
                break
            if tuple(_model.hidden_layer_sizes) != _hidden:
                train_network_works = False
                _messages.append(
                    f"With hidden_layers = {_hidden}, the network's "
                    + f"hidden_layer_sizes is {_model.hidden_layer_sizes}."
                )
            if _model.alpha != _alpha:
                train_network_works = False
                _messages.append(
                    f"With alpha = {_alpha}, the network's alpha is {_model.alpha}."
                )
            if _model.max_iter != 1000 or _model.random_state != 1:
                train_network_works = False
                _messages.append("Use max_iter = 1000 and random_state = 1.")
            if not hasattr(_model, "coefs_"):
                train_network_works = False
                _messages.append("Your network hasn't been fit. Did you call fit?")
            elif accuracy(_model.predict(_X), _y) < 0.9:
                train_network_works = False
                _messages.append("Your network didn't learn this easy data set. "
                                 + "Did you fit it to X and y?")
        except Exception as _error:
            train_network_works = False
            _messages.append(
                f"Calling your function gave an error: {type(_error).__name__}: {_error}"
            )
            break

    if train_network_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, your train_network function has a problem:")
        for _message in _messages:
            print("  " + _message)
        print("Please try again!")
    return (train_network_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Our first network

    The next cell one-hot encodes all the training and test windows with your
    `one_hot` function, and stores them in `X_train` and `X_test`.
    Then it uses your `train_network` function to train a network with **no**
    hidden layer, and compares its accuracy to our baselines.
    It also shows a ***confusion matrix***, which counts the test windows of each
    true label (rows) that the network predicted to be each label (columns).
    The numbers on the diagonal are correct predictions.
    **You do not need to edit the next cell.**

    /// note
    `network.score(X, y)` is the network's accuracy on `X` and `y`.
    ///
    """)


@app.cell
def _(
    majority_accuracy,
    mo,
    one_hot_works,
    rule_accuracy,
    test_labels,
    test_sequences,
    train_labels,
    train_network_works,
    train_sequences,
):
    if (one_hot_works and train_network_works and train_sequences is not None
            and rule_accuracy is not None):
        X_train = np.array([one_hot(_s) for _s in train_sequences])
        X_test = np.array([one_hot(_s) for _s in test_sequences])
        network = train_network(X_train, train_labels, (), 1.0)
        _predictions = network.predict(X_test)
        _classes = list(CLASS_NAMES)
        _matrix_rows = []
        for _true in _classes:
            _counts = [int(np.sum((np.array(test_labels) == _true)
                                  & (_predictions == _predicted)))
                       for _predicted in _classes]
            _matrix_rows.append(f"| **{_true}** | " + " | ".join(str(_c) for _c in _counts)
                                + " |")
        _output = mo.md(
            f"""
    | Model | Accuracy on the training set | Accuracy on the test set |
    |:--|--:|--:|
    | Predict `N` for every window | | {majority_accuracy:.3f} |
    | Your `rule_classifier` | | {rule_accuracy:.3f} |
    | Neural network with no hidden layer | {network.score(X_train, train_labels):.3f} | {network.score(X_test, test_labels):.3f} |

    **Confusion matrix** (test set; rows are the true labels, and columns are
    the network's predictions):

    | True label | Predicted `EI` | Predicted `IE` | Predicted `N` |
    |:--|--:|--:|--:|
    """
            + "\n".join(_matrix_rows)
        )
    else:
        X_train, X_test, network = None, None, None
        _output = mo.md("***Waiting — Get your `clean_windows`, `rule_classifier`, "
                        + "`one_hot`, and `train_network` functions working "
                        + "first.***")
    _output
    return X_test, X_train, network


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Bigger networks?

    Our network beats the simple rule predictor, but would a bigger network, with
    hidden layers, do even better?
    A network with more neurons has more weights, so it can learn more
    complicated patterns.
    But more weights also make it easier for a network to ***overfit***: to
    memorize the training windows, including their quirks and noise, instead of
    learning what splice sites generally have in common.
    An overfit network does great on the training set, and worse on new data.

    ***Regularization*** fights overfitting.
    With `alpha` above 0, training also penalizes large weights, so a network can
    only use a large weight if it helps a lot.
    The bigger `alpha`, the stronger the penalty.

    Soon, we'll train networks of five sizes, with strong (`alpha = 1`) and weak
    (`alpha = 0.0001`) regularization, and plot their accuracy on the training
    and test sets.
    But first, we need a function to make those plots.

    ## <font color=red> Challenge 7: Plotting the accuracies </font>

    Complete the `plot_accuracies` function below, which plots the training and
    test accuracies of networks of different sizes as two lines on the same
    axes.
    A recipe:

    1.  Make a figure with one set of axes:
        `figure, axes = plt.subplots(figsize = (7, 4))`
    2.  Plot the training accuracies against the network names, as a line with
        circles at the points:
        `axes.plot(names, train_accuracies, marker = "o", label = "Training set")`
    3.  Plot the test accuracies the same way, with `label = "Test set"`
    4.  Label the x-axis `"Hidden layers"`, and the y-axis `"Accuracy"`, with
        `axes.set_xlabel(...)` and `axes.set_ylabel(...)`
    5.  Give the plot a title with `axes.set_title(title)`, and add a legend with
        `axes.legend()`
    6.  The function already returns `figure`
    """)


@app.function
def plot_accuracies(names, train_accuracies, test_accuracies, title = ""):
    """Plot the training and test accuracies of several models as two lines.

    Args:
        names (list[str]): The name of each model.
        train_accuracies (list[float]): The accuracy of each model on the
            training set.
        test_accuracies (list[float]): The accuracy of each model on the test
            set.
        title (str): The title of the plot.

    Returns:
        matplotlib.figure.Figure: The figure (or None, until the function is
            complete).
    """
    figure = None
    # Add your code here!
    return figure


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _():
    plot_accuracies_works = True
    _messages = []
    try:
        _figure = plot_accuracies(["None", "5", "20"], [0.9, 0.95, 1.0],
                                  [0.85, 0.84, 0.8], title = "Test")
        if not isinstance(_figure, plt.Figure):
            plot_accuracies_works = False
            _messages.append(
                f"Your function should return a figure, not {type(_figure).__name__}."
            )
        elif len(_figure.axes) != 1:
            plot_accuracies_works = False
            _messages.append("Your figure should have one set of axes.")
        else:
            _axes = _figure.axes[0]
            _ys = [list(np.round(_line.get_ydata(), 6)) for _line in _axes.lines]
            if [0.9, 0.95, 1.0] not in _ys or [0.85, 0.84, 0.8] not in _ys:
                plot_accuracies_works = False
                _messages.append("Your axes should have a line for the training "
                                 + "accuracies and a line for the test accuracies.")
            if _axes.get_xlabel() == "" or _axes.get_ylabel() == "":
                plot_accuracies_works = False
                _messages.append("Both axes need labels.")
            if _axes.get_title() != "Test":
                plot_accuracies_works = False
                _messages.append("Your plot should use the title argument.")
            if _axes.get_legend() is None:
                plot_accuracies_works = False
                _messages.append("Your plot needs a legend.")
            else:
                _labels = [_t.get_text() for _t in _axes.get_legend().get_texts()]
                if "Training set" not in _labels or "Test set" not in _labels:
                    plot_accuracies_works = False
                    _messages.append('Your legend should have the labels "Training '
                                     + 'set" and "Test set".')
            _tick_labels = [_t.get_text() for _t in _axes.get_xticklabels()]
            if _tick_labels != ["None", "5", "20"]:
                plot_accuracies_works = False
                _messages.append("Plot the accuracies against the names (so the "
                                 + "x-axis is labeled with the names).")
        if isinstance(_figure, plt.Figure):
            plt.close(_figure)
    except Exception as _error:
        plot_accuracies_works = False
        _messages.append(
            f"Calling your function gave an error: {type(_error).__name__}: {_error}"
        )

    if plot_accuracies_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, your plot_accuracies function has a problem:")
        for _message in _messages:
            print("  " + _message)
        print("Please try again!")
    return (plot_accuracies_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## The experiment

    The next cell trains 10 networks: five different sizes, each with strong and
    with weak regularization.
    It uses your `train_network` function, and plots the results with your
    `plot_accuracies` function.
    The sizes are no hidden layer, one hidden layer of 5, 20, or 100 neurons, and
    two hidden layers of 100 neurons.
    **You do not need to edit the next cell.**

    /// note
    The next cell takes 10 to 20 seconds to run; that is normal.
    ///
    """)


@app.cell
def _(X_test, X_train, mo, plot_accuracies_works, test_labels, train_labels):
    if X_train is not None and plot_accuracies_works:
        _sizes = [(), (5,), (20,), (100,), (100, 100)]
        _names = ["None", "5", "20", "100", "100, 100"]
        trained_networks = {}
        _figures = []
        _rows = []
        for _alpha, _strength in [(1.0, "Strong"), (0.0001, "Weak")]:
            _train_accuracies = []
            _test_accuracies = []
            for _size, _name in zip(_sizes, _names):
                _model = train_network(X_train, train_labels, _size, _alpha)
                trained_networks[(_size, _alpha)] = _model
                _train_accuracies.append(_model.score(X_train, train_labels))
                _test_accuracies.append(_model.score(X_test, test_labels))
                _rows.append(f"| {_name} | {_strength} (alpha = {_alpha:g}) | "
                             + f"{_train_accuracies[-1]:.3f} | "
                             + f"{_test_accuracies[-1]:.3f} |")
            _figure = plot_accuracies(
                _names, _train_accuracies, _test_accuracies,
                title = f"{_strength} regularization (alpha = {_alpha:g})")
            _figure.axes[0].set_ylim(0.9, 1.005)
            _figures.append(_figure)
        _output = mo.vstack([
            mo.hstack(_figures),
            mo.md("| Hidden layers | Regularization | Training accuracy | Test "
                  + "accuracy |\n|:--|:--|--:|--:|\n" + "\n".join(_rows)),
        ])
    else:
        trained_networks = None
        _output = mo.md("***Waiting — Get all your functions so far, including "
                        + "`plot_accuracies`, working first.***")
    _output
    return (trained_networks,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 8: Is bigger better? </font>

    Double-click this cell and answer the questions below.

    1.  **How do the accuracies on the training set compare to the accuracies on
        the test set? What does that tell you?**

        **Answer**:

    2.  **With strong regularization, did adding hidden layers, or more neurons,
        improve the accuracy on the test set? Why do you think that is?**
        (Hint: Think about what you saw in the base frequencies, and how well our
        PWM neuron did.)

        **Answer**:

    3.  **What happened to the training and test accuracies when we used weak
        regularization instead of strong regularization? Why?**

        **Answer**:
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Part 5: Opening the black box

    Neural networks are often called ***black boxes***, because it's hard to see
    **why** they make the predictions they do.
    But we can look inside.

    ## Looking at the network with no hidden layer

    For a network with **no** hidden layer, the weights tell the whole story:
    Each output neuron (`EI`, `IE`, and `N`) has one weight for each base at each
    position, just like our PWM neuron.
    The cell below plots the weights the network learned
    (**you don't need to edit it**).
    """)


@app.cell
def _(mo, network, trained_networks):
    mo.stop(
        network is None or trained_networks is None,
        mo.md("***Waiting — Get all your functions so far working first.***"),
    )

    # The weights of the network with no hidden layer: one column per class
    _weights = network.coefs_[0]
    _limit = np.abs(_weights).max()
    _weight_figure, _weight_axes = plt.subplots(3, 1, figsize = (11, 5.5))
    for _axes, _label in zip(_weight_axes, CLASS_NAMES):
        _k = list(network.classes_).index(_label)
        plot_weight_image(_weights[:, _k], f"Weights for {_label}: "
                          + f"{CLASS_NAMES[_label]}", axes = _axes, limit = _limit)
    _weight_figure.tight_layout()

    mo.vstack([
        mo.md("**The weights of the network with no hidden layer** (red: evidence "
              + "for; blue: evidence against)"),
        _weight_figure,
    ])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Looking inside networks with hidden layers

    For networks with hidden layers, the weights are much harder to read.

    Instead, we can do an experiment, just like a geneticist would: **mutate**
    each position, and see how much the network's prediction changes.
    This is called ***in silico mutagenesis***.
    For each test window of a class, at each position, we try each of the other
    three bases, and record the biggest drop in the network's probability for the
    window's true class.

    The next cell defines the `mutation_effects` function that performs ***in silico
    mutagenesis*** on a model.
    The second cell uses this function and plots the average drop at each position,
    for the network with one hidden layer of 20 neurons (with strong
    regularization).
    A tall bar means the network relies on that position.

    **You do not need to edit the next two cells.**
    """)


@app.function
def mutation_effects(model, sequences, label):
    """Calculate the average biggest drop in P(label) from a mutation at each position.

    Returns:
        numpy.ndarray: The average drop at each position of the window.
    """
    X = np.array([one_hot(sequence) for sequence in sequences])
    k = list(model.classes_).index(label)
    original = model.predict_proba(X)[:, k]
    effects = np.zeros(WINDOW_LENGTH)
    for position in range(WINDOW_LENGTH):
        biggest_drops = np.zeros(len(sequences))
        for b in range(4):
            mutated = X.copy()
            mutated[:, 4 * position:4 * position + 4] = 0
            mutated[:, 4 * position + b] = 1
            drops = original - model.predict_proba(mutated)[:, k]
            biggest_drops = np.maximum(biggest_drops, drops)
        effects[position] = biggest_drops.mean()
    return effects


@app.cell
def _(mo, network, test_labels, test_sequences, trained_networks):
    mo.stop(
        network is None or trained_networks is None,
        mo.md("***Waiting — Get all your functions so far working first.***"),
    )

    # In silico mutagenesis of the network with one hidden layer of 20 neurons
    _model = trained_networks[((20,), 1.0)]
    _effect_figure, _effect_axes = plt.subplots(2, 1, figsize = (11, 5.2),
                                                sharex = True)
    for _axes, _label, _color in zip(_effect_axes, ["EI", "IE"],
                                     ["firebrick", "steelblue"]):
        _windows = [_s for _s, _l in zip(test_sequences, test_labels)
                    if _l == _label]
        _effects = mutation_effects(_model, _windows, _label)
        _axes.bar(range(WINDOW_LENGTH), _effects, color = _color)
        _axes.axvline(29.5, color = "black", linestyle = "--", linewidth = 1)
        _axes.set_ylabel("Average drop")
        _axes.set_title(f"Mutating {_label} windows: {CLASS_NAMES[_label]} "
                        + "(20 hidden neurons)", fontsize = 11)
    _effect_axes[-1].set_xticks(range(WINDOW_LENGTH), POSITION_LABELS,
                                rotation = 90, fontsize = 7)
    _effect_axes[-1].set_xlabel("Position (relative to the junction)")
    _effect_figure.tight_layout()
    mo.vstack([
        mo.md("**In silico mutagenesis of the network with 20 hidden neurons**"),
        _effect_figure,
    ])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 9: What did the networks learn? </font>

    Double-click this cell and answer the questions below.

    1.  **Which positions does the network with 20 hidden neurons rely on most for
        donors? For acceptors? How do these match the patterns you described in
        Challenge 2?**

        **Answer**:

    2.  **Compare the weights of the network with no hidden layer for `EI` to the
        weights of the PWM neuron we built by counting in Part 3. How are they
        similar? Why might they be different in some places?**

        **Answer**:
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Part 6: Splice sites in a real gene

    Our network is right about 96% of the time on the test set.
    But how would it do in a real gene?
    Let's try the human ***β-globin*** gene (*HBB*), which makes part of the
    hemoglobin in our red blood cells.
    It is 1,608 bases long, with three exons and two introns, so it has two real
    donors and two real acceptors.
    You might remember it from the end of the HMM slides!

    The next two cells define a function for downloading a FASTA-formatted file and
    use it to download the *HBB* gene, along with 30 extra bases on each side, so
    that we can make a full window around any position in the gene.
    We call this sequence `padded_gene`.
    The second cell also counts the GTs and AGs in the gene.
    **You do not need to edit the next two cells.**
    """)


@app.function
def read_fasta_url(url):
    """Download a FASTA file with one sequence, and return the sequence.

    Returns:
        str: The sequence, in uppercase.
    """
    import urllib.request

    with urllib.request.urlopen(url) as response:
        text = response.read().decode("utf-8")
    sequence_lines = []
    for line in text.splitlines():
        if not line.startswith(">"):
            sequence_lines.append(line.strip())
    return "".join(sequence_lines).upper()


@app.cell
def _(mo):
    padded_gene = read_fasta_url(HBB_FASTA_URL)

    _gene = padded_gene[FLANK:-FLANK]
    _gt_count = sum(1 for _i in range(len(_gene) - 1) if _gene[_i:_i + 2] == "GT")
    _ag_count = sum(1 for _i in range(len(_gene) - 1) if _gene[_i:_i + 2] == "AG")
    mo.md(
        f"""
    The gene has {len(_gene):,} bases ({len(padded_gene):,} with the extra bases),
    with **{_gt_count} GTs** and **{_ag_count} AGs**, but only 2 real donors and 2
    real acceptors.
    """
    )
    return (padded_gene,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The next cell defines a `probability_of` function that predicts the probability
    that a window has a given label.
    **You don't need to edit it**.
    """)


@app.function
def probability_of(model, window, label):
    """Predict the probability that a window has the given label.

    Args:
        model (sklearn.neural_network.MLPClassifier): A trained network.
        window (str): A window of 60 bases.
        label (str): "EI", "IE", or "N".

    Returns:
        float: The network's probability of the label.

    Examples:
        >>> probability_of(network, "A" * 60, "N")  # doctest: +SKIP
        0.99...
    """
    probabilities = model.predict_proba(np.array([one_hot(window)]))[0]
    return float(probabilities[list(model.classes_).index(label)])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 10: Scanning a gene </font>

    Complete the `scan_gene` function below, which finds every GT (or AG) in the
    gene, and uses a trained network to predict the probability that each one is
    a donor (or acceptor).

    First, where is the window for each GT or AG?

    -   For a **donor**, the junction is right **before** the GT, so if the GT
        starts at position `position` of the gene, the junction is at
        `position`
    -   For an **acceptor**, the junction is right **after** the AG, so if the AG
        starts at position `position`, the junction is at `position + 2`

    Because `padded_gene` has `padding_length` extra bases at the start, position
    `p` of the gene is position `p + padding_length` of `padded_gene`.
    The window has half of its bases before the junction and half after it, so
    it starts `window_length // 2` bases before the junction, at position
    `padding_length + junction - window_length // 2` of `padded_gene`.
    For *HBB*, `padding_length` is 30 and `window_length` is 60, so the window
    starts at position `30 + junction - 30`, which is simply `junction`.
    But writing it out in full means our function also works for genes with a
    different amount of padding, or for networks trained on longer or shorter
    windows.

    /// tip
    `//` divides two numbers and rounds down to a whole number (an integer), so
    `60 // 2` is `30`, and `7 // 2` is `3`.
    We need a whole number here, because the positions in a slice must be
    integers (`60 / 2` gives `30.0`, which can't be used in a slice).
    ///

    A recipe:

    1.  Loop over the positions of the gene, from 0 to `gene_length - 2` (so that
        there's room for two bases): `for position in range(gene_length - 1):`
    2.  Get the two bases that start at `position` of the gene:
        `padded_gene[padding_length + position : padding_length + position + 2]`
    3.  If these two bases are the `motif` (`"GT"` or `"AG"`):
        1.  Find the `junction`: `position` if `label` is `"EI"`, and
            `position + 2` if `label` is `"IE"`
        2.  Find where the window starts in `padded_gene`:
            `start = padding_length + junction - window_length // 2`
        3.  Get the window: `padded_gene[start : start + window_length]`
        4.  Append `position` to `positions`, and append the network's
            probability for the window to `probabilities`, using the
            `probability_of` function defined above:
            `probability_of(model, window, label)`
    """)


@app.function
def scan_gene(
    model,
    padded_gene,
    motif,
    label,
    padding_length = FLANK,
    window_length = WINDOW_LENGTH,
):
    """Predict the probability that each GT (or AG) of a gene is a splice site.

    Args:
        model (sklearn.neural_network.MLPClassifier): A trained network.
        padded_gene (str): The gene, with padding_length extra bases on each
            side.
        motif (str): "GT" (for donors) or "AG" (for acceptors).
        label (str): "EI" (for donors) or "IE" (for acceptors).
        padding_length (int): The number of extra bases on each side of the
            gene (at least window_length // 2, so that every window fits).
        window_length (int): The length of each window in bases (an even
            number, so that half of the window is on each side of the
            junction).

    Returns:
        tuple[list[int], list[float]]: The position in the gene where each motif
            starts, and the network's probability that it is a splice site.

    Raises:
        ValueError: If window_length is odd, or padding_length is less than
            window_length // 2.
    """
    # Make sure every window fits: `raise` stops the function with an error
    # message if it can't
    if window_length % 2 != 0:
        raise ValueError(
            f"window_length ({window_length}) must be an even number, so that "
            + "half of the window is on each side of the junction"
        )
    if padding_length < window_length // 2:
        raise ValueError(
            f"padding_length ({padding_length}) must be at least window_length "
            + f"// 2 ({window_length // 2}), so that every window fits"
        )

    # Get the length of just the gene (ignoring the flanking bases)
    gene_length = len(padded_gene) - 2 * padding_length
    positions = []
    probabilities = []
    # Add your code here!
    return positions, probabilities


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The cell below tests your function.
    **Note**: You do not need to edit the code in the cell below.
    """)


@app.cell
def _(one_hot_works):
    scan_gene_works = True
    _messages = []

    class _FakeNetwork:
        """A fake trained network, whose probability of EI is the fraction of A's
        in the window, and whose probability of IE is the fraction of C's."""

        classes_ = np.array(["EI", "IE", "N"])

        def __init__(self, window_length):
            self.window_length = window_length

        def predict_proba(self, X):
            if X.shape[1] != 4 * self.window_length:
                raise ValueError(
                    f"one of your windows has {X.shape[1] // 4} bases, but it "
                    + f"should have {self.window_length}"
                )
            _a = X[:, 0::4].mean(axis = 1)
            _c = X[:, 1::4].mean(axis = 1)
            return np.column_stack([_a, _c, 1 - _a - _c])

    def _expected(_padded, _motif, _label, _padding, _window_length):
        _positions, _probabilities = [], []
        for _p in range(len(_padded) - 2 * _padding - 1):
            if _padded[_padding + _p:_padding + _p + 2] == _motif:
                _j = _p if _label == "EI" else _p + 2
                _start = _padding + _j - _window_length // 2
                _w = _padded[_start:_start + _window_length]
                _positions.append(_p)
                _probabilities.append(_w.count("A" if _label == "EI" else "C")
                                      / _window_length)
        return _positions, _probabilities

    if not one_hot_works:
        scan_gene_works = False
        _messages.append("Get your one_hot function working first.")
    else:
        _rng = np.random.default_rng(10)
        _random_bases = "".join(_rng.choice(list(BASES), size = 300))
        _short = "AAGTAAGTCCAGGTT"
        # Each case: padded gene, motif, label, padding length, window length
        _cases = [
            (_random_bases[:260], "GT", "EI", 30, 60),
            (_random_bases[:260], "AG", "IE", 30, 60),
            ("T" * 30 + _short + "G" * 30, "GT", "EI", 30, 60),
            ("T" * 30 + _short + "G" * 30, "AG", "IE", 30, 60),
            ("C" * 70, "GT", "EI", 30, 60),
            # More padding than half the window
            (_random_bases[:280], "GT", "EI", 40, 60),
            (_random_bases[:280], "AG", "IE", 40, 60),
            # A shorter window
            ("T" * 10 + _short + "G" * 10, "GT", "EI", 10, 20),
            (_random_bases[:220], "AG", "IE", 15, 20),
        ]
        for _gene, _motif, _label, _padding, _window_length in _cases:
            _want = _expected(_gene, _motif, _label, _padding, _window_length)
            try:
                _got = scan_gene(_FakeNetwork(_window_length), _gene, _motif, _label,
                                 padding_length = _padding,
                                 window_length = _window_length)
                _ok = (list(_got[0]) == _want[0]
                       and np.allclose(_got[1], _want[1]))
                _shown = (f"positions {list(_got[0])[:8]}, probabilities "
                          + f"{np.round(_got[1], 3).tolist()[:8]}")
            except Exception as _error:
                _ok = False
                _shown = f"an error ({type(_error).__name__}: {_error})"
            if not _ok:
                scan_gene_works = False
                _messages.append(
                    f"Scanning a {len(_gene) - 2 * _padding}-base gene for {_motif} "
                    + f"({_label}) with padding_length = {_padding} and "
                    + f"window_length = {_window_length}: "
                    + f"expected positions {_want[0][:8]}, "
                    + f"probabilities {np.round(_want[1], 3).tolist()[:8]} (first "
                    + f"8 shown); got {_shown}"
                )

        # The checks at the top of the function should reject windows that
        # can't fit
        for _padding, _window_length in [(5, 60), (30, 61)]:
            try:
                scan_gene(_FakeNetwork(_window_length), "A" * 100, "GT", "EI",
                          padding_length = _padding,
                          window_length = _window_length)
                _raised = False
            except ValueError:
                _raised = True
            except Exception:
                _raised = False
            if not _raised:
                scan_gene_works = False
                _messages.append(
                    f"With padding_length = {_padding} and window_length = "
                    + f"{_window_length}, scan_gene should raise a ValueError. "
                    + "Did you change the checks at the top of the function?"
                )

    if scan_gene_works:
        print("Yay, your function passed the test!")
    else:
        print("Sorry, your scan_gene function has a problem:")
        for _message in _messages:
            print("  " + _message)
        print("Please try again!")
    return (scan_gene_works,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Scanning *HBB*

    The second cell below uses your `scan_gene` function and our network with no
    hidden layer to score every GT and AG in *HBB*.
    In the plot, the orange boxes are the exons, each bar above the gene is a GT,
    and each bar below the gene is an AG.
    The height of each bar is the network's probability that it is a splice site,
    the dotted lines mark a probability of 0.5, and the real splice sites are red.
    The table shows how the network ***ranked*** the real splice sites among all
    the GTs (or AGs), from the highest probability (rank 1) to the lowest.
    **You do not need to edit the next two cells.**
    """)


@app.function
def plot_gene_scan(gt_positions, gt_probabilities, ag_positions,
                   ag_probabilities):
    """Plot the probability of each GT (up) and AG (down) along HBB.

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    gene_length = HBB_EXONS[-1][1]
    figure, axes = plt.subplots(figsize = (11, 5))
    for positions, probabilities, sign, real in [
            (gt_positions, gt_probabilities, 1, HBB_DONOR_GTS),
            (ag_positions, ag_probabilities, -1, HBB_ACCEPTOR_AGS)]:
        for position, probability in zip(positions, probabilities):
            is_real = position in real
            axes.vlines(position, sign * 0.15, sign * (0.15 + probability),
                        color = "firebrick" if is_real else "gray",
                        linewidth = 3 if is_real else 1.2,
                        zorder = 3 if is_real else 2)
        axes.axhline(sign * 0.65, color = "black", linestyle = ":", linewidth = 1)
    for start, end in HBB_EXONS:
        axes.add_patch(plt.Rectangle((start, -0.1), end - start, 0.2,
                                     facecolor = "darkorange", edgecolor = "black",
                                     zorder = 4))
    axes.plot([0, gene_length], [0, 0], color = "black", linewidth = 2, zorder = 1)
    axes.set_xlim(-20, gene_length + 20)
    axes.set_ylim(-1.2, 1.2)
    axes.set_yticks([-1.15, -0.65, -0.15, 0.15, 0.65, 1.15],
                    ["1", "0.5", "0", "0", "0.5", "1"])
    axes.text(-0.07, 0.75, "GT: probability\nof a donor", transform = axes.transAxes,
              ha = "right", va = "center", fontsize = 10)
    axes.text(-0.07, 0.25, "AG: probability\nof an acceptor",
              transform = axes.transAxes, ha = "right", va = "center",
              fontsize = 10)
    axes.set_xlabel("Position in the gene")
    axes.set_title("Scanning HBB (red: real splice sites)")
    axes.spines[["top", "right"]].set_visible(False)
    figure.tight_layout()
    return figure


@app.cell
def _(mo, network, padded_gene, scan_gene_works):
    mo.stop(
        network is None or not scan_gene_works,
        mo.md("***Waiting — Get all your functions so far, including "
              + "`scan_gene`, working first.***"),
    )

    _gt_positions, _gt_probabilities = scan_gene(network, padded_gene, "GT", "EI")
    _ag_positions, _ag_probabilities = scan_gene(network, padded_gene, "AG", "IE")

    def _ranks(_positions, _probabilities, _real):
        _order = np.argsort(-np.array(_probabilities))
        _rank_of = {_positions[_i]: _r + 1 for _r, _i in enumerate(_order)}
        return ", ".join(
            f"{_rank_of[_p]} (P = {_probabilities[_positions.index(_p)]:.2f})"
            for _p in _real
        )

    mo.vstack([
        plot_gene_scan(_gt_positions, _gt_probabilities, _ag_positions,
                       _ag_probabilities),
        mo.md(
            f"""
    | | GTs (potential donors) | AGs (potential acceptors) |
    |:--|--:|--:|
    | Number in the gene | {len(_gt_positions)} | {len(_ag_positions)} |
    | Ranks of the 2 real sites (and their probabilities) | {_ranks(_gt_positions, _gt_probabilities, HBB_DONOR_GTS)} | {_ranks(_ag_positions, _ag_probabilities, HBB_ACCEPTOR_AGS)} |
    | Number with a probability above 0.5 | {sum(_p > 0.5 for _p in _gt_probabilities)} | {sum(_p > 0.5 for _p in _ag_probabilities)} |
    """
        ),
    ])


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## <font color=red> Challenge 11: Interpreting the results of the *HBB* gene </font>

    Double-click this cell and answer the questions below.

    1.  **How did the network rank the real splice sites of *HBB*? How many GTs
        and AGs that are **not** splice sites did it give a probability above
        0.5?**

        **Answer**:

    2.  **Our network is right about 96% of the time on the test set. Why does it
        find so many false splice sites in a real gene?**
        (Hint: Think about how the `N` windows in our data were chosen, and your
        answer to Challenge 2, Question 3.)

        **Answer**:

    3.  **How could a gene finder do better? What other information, besides
        the 60 bases around a GT or AG, could it use?**
        (Hint: Think back to the HMM exercise.)

        **Answer**:

    ### A note for the curious

    The training data include 87 windows from primate globin genes (for example,
    from macaque *HBD* and lemur *HBB*), so the network has seen close relatives of
    these splice sites.
    Trained without them, the exon 1 donor drops from 3rd to 8th, the other
    three real sites still rank 1st to 3rd, and the false positives barely
    change (11 GTs and 15 AGs above 0.5).
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Recap

    -   In ***supervised learning***, a model learns to predict ***labels*** from
        labeled examples
    -   **Clean** your data, and remove **duplicates** before splitting it, to
        avoid ***data leakage***
    -   Always **test** a model on data it wasn't trained on, and compare it to
        simple ***baselines***
    -   ***One-hot encoding*** turns DNA into numbers that a model can use
    -   A ***neuron*** is a weighted sum plus a bias, squashed by a function like
        the sigmoid; a ***position weight matrix*** is a single neuron
    -   A ***neural network*** stacks neurons in layers, and ***training*** nudges
        its weights to make its predictions better (***gradient descent***)
    -   Bigger networks can ***overfit***; ***regularization*** helps, and when
        the signal is simple, the **simplest** network is as good as any
    -   We can look inside a network, with its weights or with ***in silico
        mutagenesis***, and here the networks rediscovered the textbook
        consensus of splice sites
    -   A high accuracy on a curated test set doesn't guarantee good performance
        on real data: In a real gene, most GTs and AGs are decoys, and finding
        genes takes more information, like the gene structure an HMM can model

    Today's best splice-site predictors are ***deep*** neural networks, with
    dozens of layers, that look at thousands of bases around each GT or AG, and
    are trained on tens of thousands of human genes.
    With that much data, and with patterns that are much more complicated than a
    consensus at fixed positions, bigger networks really do help!
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## How to submit your notebook on Canvas

    Once you've completed this notebook, follow these steps to submit
    it on Canvas.

    1. Save the notebook by clicking the disk icon near the bottom-right of
       the notebook page (or use the `Ctrl + S` keyboard shortcut).
       Marimo is good about auto saving, but it doesn't hurt to be sure!
    2. Download the notebook as a PDF.
       To do this, click the icon near the top-right of the page that has three
       horizontal lines, then click "Download", and then "Download as PDF".
       In the pop-up window, leave all the settings at their defaults and
       click "Export PDF".
    3. Go to the corresponding Lab Exercise assignment on Canvas and upload the
       PDF file of your notebook to complete the assignment.
    """)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Acknowledgements

    The splice-junction data are from the UCI Machine Learning Repository
    ("Molecular Biology (Splice-junction Gene Sequences)," CC BY 4.0,
    https://doi.org/10.24432/C5M888), donated by G. Towell, M. Noordewier, and
    J. Shavlik, who used them in Noordewier, M. O., G. G. Towell, and J. W.
    Shavlik (1991), "Training knowledge-based neural networks to recognize genes
    in DNA sequences," *Advances in Neural Information Processing Systems* 3.
    The *HBB* gene is the MANE Select transcript (Morales *et al.*, 2022,
    *Nature* 604:310–315), from the GRCh38 human genome assembly, downloaded from
    the UCSC Genome Browser (Kent *et al.*, 2002, *Genome Research* 12:996–1006).
    The neural networks are from scikit-learn (Pedregosa *et al.*, 2011,
    *Journal of Machine Learning Research* 12:2825–2830).
    I used Anthropic's Claude (Opus 5.5 model) to help draft this notebook.
    """)


if __name__ == "__main__":
    app.run()
