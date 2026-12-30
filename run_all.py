"""Run every step of the paper, in order.

    python run_all.py           scripts 01 to 07 (downloads the published census if it is missing)
    python run_all.py --test    only the fast checks on published examples
"""
import glob
import os
import subprocess
import sys

import get_wheelscode

REPO = os.path.dirname(os.path.abspath(__file__))


def run(*args):
    subprocess.run([sys.executable, *args], cwd=REPO, check=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        run("-m", "pytest", "-q", "tests")
    elif sys.argv[1:]:
        sys.exit(__doc__)
    else:
        get_wheelscode.download()
        for script in ("enumerate_apex_links.py", "classify_l28_codes.py", "check_nonconvexity_certificates.py", "check_wheel_census.py", "check_convex_realizations.py", "check_split_cover_family.py", "check_absorption_census.py"):
            run(os.path.join(REPO, "scripts", script))
