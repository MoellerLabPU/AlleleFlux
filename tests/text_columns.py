"""One question the tests ask about a column: is it plain text?

Why a helper.  Several tests pin that a label column (sample, group, gene,
status word ...) comes back as ordinary text and not as a pandas category.
They used to ask ``column.dtype == object``.  That is how pandas 2 stores
text, but pandas 3 has a text type of its own, so the same column now reads:

    pandas 2.3    text column -> dtype object
    pandas 3.x    text column -> dtype str

Asking for ``object`` therefore fails on pandas 3 although nothing about the
column changed.  And pandas' own check cannot be used alone, because it says
yes to a category of words as well (seen on pandas 2.3.3 and 3.1.2):

    pd.api.types.is_string_dtype(pd.Series(["a"]).astype("category"))   -> True

So the question is asked here once, the same way on every pandas version.
"""

import pandas as pd


def is_plain_text(column: pd.Series) -> bool:
    """True when ``column`` holds text and is not a category.

    Example
    -------
    >>> is_plain_text(pd.Series(["s1", "s2"]))
    True
    >>> is_plain_text(pd.Series(["s1", "s2"]).astype("category"))
    False
    >>> is_plain_text(pd.Series([1, 2]))
    False
    """
    if isinstance(column.dtype, pd.CategoricalDtype):
        return False
    # Given the column (not its dtype), pandas also looks inside an ``object``
    # column and says yes only when every value in it is text.
    return bool(pd.api.types.is_string_dtype(column))
