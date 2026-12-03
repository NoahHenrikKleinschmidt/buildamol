import sys
from types import ModuleType, SimpleNamespace

import buildamol.utils.visual as visual


def _mock_ipython_display(monkeypatch, display):
    ipython = ModuleType("IPython")
    ipython.__path__ = []
    display_module = ModuleType("IPython.display")
    display_module.display = display
    display_module.SVG = lambda data: ("svg", data)
    ipython.display = display_module
    monkeypatch.setitem(sys.modules, "IPython", ipython)
    monkeypatch.setitem(sys.modules, "IPython.display", display_module)


def test_notebook_detection_uses_ipython_kernel(monkeypatch):
    ipython = ModuleType("IPython")
    shell = SimpleNamespace(config={"IPKernelApp": {}})
    ipython.get_ipython = lambda: shell
    monkeypatch.setitem(sys.modules, "IPython", ipython)

    assert visual._is_jupyter_notebook()

    shell.config = {}
    assert not visual._is_jupyter_notebook()


def test_viewer_displays_automatically(monkeypatch):
    viewer = object.__new__(visual.Chem2DViewer)
    output = object()
    shown = []
    displayed = []

    def show():
        shown.append(True)
        return output

    monkeypatch.setattr(viewer, "show", show)
    _mock_ipython_display(monkeypatch, displayed.append)

    viewer._ipython_display_()

    assert shown == [True]
    assert displayed == [output]


def test_chem2d_show_displays_inline_in_notebook(monkeypatch):
    image = object()
    displayed = []
    viewer = object.__new__(visual.Chem2DViewer)
    viewer._drawer_type = "png"
    monkeypatch.setattr(viewer, "draw", lambda **kwargs: image)
    monkeypatch.setattr(visual, "_is_jupyter_notebook", lambda: True)
    _mock_ipython_display(monkeypatch, displayed.append)

    viewer.show()

    assert displayed == [image]


def test_chem2d_svg_show_displays_inline_in_notebook(monkeypatch):
    svg = "<svg></svg>"
    displayed = []
    viewer = object.__new__(visual.Chem2DViewer)
    viewer._drawer_type = "svg"
    monkeypatch.setattr(viewer, "draw", lambda **kwargs: svg)
    monkeypatch.setattr(visual, "_is_jupyter_notebook", lambda: True)
    _mock_ipython_display(monkeypatch, displayed.append)

    viewer.show()

    assert displayed == [("svg", svg)]


def test_chem2d_show_uses_image_viewer_outside_notebook(monkeypatch):
    image = SimpleNamespace(shown=False)
    image.show = lambda: setattr(image, "shown", True)
    viewer = object.__new__(visual.Chem2DViewer)
    viewer._drawer_type = "png"
    monkeypatch.setattr(viewer, "draw", lambda **kwargs: image)
    monkeypatch.setattr(visual, "_is_jupyter_notebook", lambda: False)

    viewer.show()

    assert image.shown


def test_ngl_show_displays_widget_in_notebook(monkeypatch):
    widget = object()
    displayed = []
    nglview = ModuleType("nglview")
    nglview.show_file = lambda file, ext: widget
    monkeypatch.setitem(sys.modules, "nglview", nglview)
    _mock_ipython_display(monkeypatch, displayed.append)
    viewer = object.__new__(visual.NglViewer)
    viewer.pdb = "PDB"
    viewer._pending_highlights = []

    viewer._ipython_display_()

    assert displayed == [widget]
