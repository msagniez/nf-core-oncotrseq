#!/usr/bin/env python3
"""Smaller copies of figures, for the report. Usage: resize_figures.py <max width> <directory> <figures>"""

import sys
from pathlib import Path

from PIL import Image

Image.MAX_IMAGE_PIXELS = None  # the figures of FIGENO are about 19000 pixels wide

width, directory = int(sys.argv[1]), Path(sys.argv[2])
directory.mkdir()
for figure in sys.argv[3:]:
    image = Image.open(figure).convert("RGB")
    image.thumbnail((width, image.height), Image.LANCZOS)
    image.save(directory / Path(figure).name, optimize=True)
