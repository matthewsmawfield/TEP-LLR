"""Decode the UTC normal-point epochs embedded in the archived MINI records."""
import re
from datetime import datetime
from astropy.time import Time


def decode_mini_utc(token, expected_year=None):
    """Return the first valid YYYYMMDDhhmmss epoch (possibly after a prefix).

    expected_year prevents an unrelated metadata digit sequence from being used.
    Precision is one second, the precision retained in the archive epoch field.
    """
    for match in re.finditer(r"(?=((?:19|20)\d{12}))", token):
        stamp = match.group(1)
        if expected_year is not None and int(stamp[:4]) != int(expected_year):
            continue
        try:
            dt = datetime.strptime(stamp, "%Y%m%d%H%M%S")
        except ValueError:
            continue
        return Time(dt, format="datetime", scale="utc")
    raise ValueError(f"No valid full UTC epoch in MINI token {token[:32]!r}")
