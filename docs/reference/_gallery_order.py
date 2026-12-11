"""The order of the examples within each folder of the gallery, for sphinx-gallery's ``within_subsection_order``.

The tutorials (``examples/tutorials/``) are a path, lessons read in order, so they keep the order of their file names, which number
them. Every other folder keeps sphinx-gallery's default, the number of code lines. ``conf.py`` names this class by its fully qualified
name, which keeps the configuration cacheable.
"""

from pathlib import Path

from sphinx_gallery.sorting import NumberOfCodeLinesSortKey


class TutorialsInOrder(NumberOfCodeLinesSortKey):
    """File names in the tutorials' folder, the number of code lines elsewhere (a folder's keys are all of one kind)."""

    def __call__(self, filename):
        if Path(self.src_dir).name == "tutorials":
            return str(filename)
        return super().__call__(filename)
