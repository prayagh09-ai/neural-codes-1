"""Download the published Wheels census, which has no license file."""

import os
import subprocess

URL = "https://github.com/aruysdeperez/WheelsCode.git"
TARGET = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "wheelscode", "WheelsCode-main")


def download():
    """Clone the census unless it is already present."""
    if not os.path.isdir(TARGET):
        os.makedirs(os.path.dirname(TARGET), exist_ok=True)
        subprocess.run(["git", "clone", "--depth", "1", URL, TARGET], check=True)

if __name__ == "__main__":
    download()
