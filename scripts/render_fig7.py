"""Render meshes side by side in the style of Tusqh Fig. 7 (pvpython).

usage: pvpython render_fig7.py OUT.png TITLE1 MESH1.vtk [TITLE2 MESH2.vtk ...]
The input curves are read from MESH.poly.vtk next to each mesh.
"""
import os
import sys
from paraview.simple import (CreateView, Delete, GetLayout, OpenDataFile,
                             CreateLayout, ResetCamera,
                             SaveScreenshot, Show, Text)

out = sys.argv[1]
pairs = list(zip(sys.argv[2::2], sys.argv[3::2]))
layout = CreateLayout("fig7")
views = []
for k, (title, mesh) in enumerate(pairs):
    v = CreateView("RenderView")
    v.OrientationAxesVisibility = 0
    try:
        v.UseColorPaletteForBackground = 0
    except AttributeError:
        pass
    v.Background = [1, 1, 1]
    m = OpenDataFile(mesh)
    d = Show(m, v)
    d.SetRepresentationType("Surface With Edges")
    d.ColorArrayName = [None, ""]
    d.DiffuseColor = [0.78, 0.84, 1.0]
    d.EdgeColor = [0.1, 0.1, 0.85]
    poly = mesh[:-4] + ".poly.vtk"
    if os.path.exists(poly):
        p = OpenDataFile(poly)
        dp = Show(p, v)
        dp.SetRepresentationType("Wireframe")
        dp.ColorArrayName = [None, ""]
        dp.AmbientColor = dp.DiffuseColor = [0.05, 0.5, 0.15]
        dp.LineWidth = 1.5
    t = Text(Text=title)
    dt = Show(t, v)
    dt.Color = [0, 0, 0]
    dt.FontSize = 14
    dt.WindowLocation = "Upper Center"
    v.InteractionMode = "2D"
    ResetCamera(v)
    views.append(v)
# equal-width columns: split the right-most cell again for each view
cell = 0
for k, v in enumerate(views[:-1]):
    layout.SplitHorizontal(cell, 1.0 / (len(views) - k))
    layout.AssignView(2 * cell + 1, v)
    cell = 2 * cell + 2
layout.AssignView(cell, views[-1])
SaveScreenshot(out, layout, ImageResolution=[560 * len(pairs), 760])
print("wrote", out)
