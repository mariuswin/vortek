"""Presentation pictures of a mesh: a crinkle cut coloured by kind of cell
(hex core, prism layers, polyhedra) with the wall's surface mesh, on a
gradient background.

Run with ParaView's batch interpreter, on a case written by the mesher
(it needs the `cellKind` field the mesher writes into `0/`):

    pvbatch tools/showcase.py <case dir> <out.png> [options]

Options:
    --plane nx,ny,nz@ox,oy,oz   the cut: normal and a point on it
                                (default: normal y through the centre)
    --walls a,b                 patches to draw as the wall (default: all
                                patches of type wall)
    --whole-walls               draw the walls whole, not cut open
    --front                     keep the half of the walls in front of the
                                cut (towards the camera) instead of behind
    --eye x,y,z                 camera position (default: in front of the cut)
    --at x,y,z                  what the camera looks at (default: the
                                centre of the walls)
    --up x,y,z                  which way is up (default 0,0,1)
    --angle deg                 view angle of a perspective camera (30)
    --ortho width               parallel projection showing this width
    --size WxH                  image size in pixels (2400x1350)
    --no-legend                 leave out the legend
    --surface                   no cut: just the walls' surface mesh
    --context a,b               more patches, drawn plain (a floor, say)
    --no-walls                  only the cut (for views straight onto it)
"""

import re
import sys

from paraview.simple import (
    Clip,
    ColorBy,
    GetActiveViewOrCreate,
    GetColorTransferFunction,
    GetScalarBar,
    OpenFOAMReader,
    ReloadFiles,
    SaveScreenshot,
    Show,
    Slice,
)

HEX = [0.62, 0.74, 0.88]
LAYER = [0.96, 0.58, 0.32]
POLY = [0.50, 0.78, 0.55]
WALL = [0.82, 0.83, 0.85]
WALL_EDGE = [0.42, 0.44, 0.50]
CONTEXT = [0.90, 0.90, 0.88]
EDGE = [0.13, 0.14, 0.18]


def vec(s):
    return [float(v) for v in s.split(",")]


def parse(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    o = {"case": argv[1], "out": argv[2], "plane": None, "walls": None, "whole": False, "eye": None,
         "at": None, "up": [0, 0, 1], "angle": 30.0, "ortho": None, "size": (2400, 1350),
         "legend": True, "surface": False, "context": [], "walls_off": False, "front": False}
    it = iter(argv[3:])
    for a in it:
        if a == "--plane":
            n, p = next(it).split("@")
            o["plane"] = (vec(n), vec(p))
        elif a == "--walls":
            o["walls"] = next(it).split(",")
        elif a == "--whole-walls":
            o["whole"] = True
        elif a in ("--eye", "--at", "--up"):
            o[a[2:]] = vec(next(it))
        elif a == "--angle":
            o["angle"] = float(next(it))
        elif a == "--ortho":
            o["ortho"] = float(next(it))
        elif a == "--size":
            w, h = next(it).lower().split("x")
            o["size"] = (int(w), int(h))
        elif a == "--no-legend":
            o["legend"] = False
        elif a == "--surface":
            o["surface"] = True
        elif a == "--front":
            o["front"] = True
        elif a == "--no-walls":
            o["walls_off"] = True
        elif a == "--context":
            o["context"] = next(it).split(",")
        else:
            sys.exit("unknown option " + a)
    return o


def wall_patches(case):
    """Names of the patches of type wall, from constant/polyMesh/boundary."""
    text = open(case + "/constant/polyMesh/boundary").read()
    return re.findall(r"(\w+)\s*\{[^}]*\btype\s+wall\s*;", text)


def regions(reader, names):
    """The reader's region names for these patches (ParaView spells them
    'patch/name' in newer versions, 'name' in older ones)."""
    avail = list(reader.GetProperty("MeshRegions").Available)
    out = []
    for n in names:
        for a in avail:
            if a == n or a.endswith("/" + n):
                out.append(a)
    return out


def edges(d, width=1.0, colour=EDGE):
    d.SetRepresentationType("Surface With Edges")
    d.EdgeColor = colour
    # Some light from everywhere: a cut seen at a glancing angle would
    # otherwise come out dark.
    d.Ambient = 0.35
    d.Diffuse = 0.75
    d.LineWidth = width
    d.Specular = 0.25
    d.SpecularPower = 40.0


def main():
    o = parse(sys.argv)
    case = o["case"].rstrip("/")
    foam = case + "/case.foam"
    open(foam, "a").close()

    view = GetActiveViewOrCreate("RenderView")
    view.ViewSize = list(o["size"])
    view.OrientationAxesVisibility = 0
    try:
        view.UseColorPaletteForBackground = 0
    except AttributeError:
        pass
    try:
        view.BackgroundColorMode = "Gradient"
    except AttributeError:
        view.UseGradientBackground = 1
    view.Background = [0.98, 0.98, 0.99]
    view.Background2 = [0.80, 0.85, 0.91]
    view.UseFXAA = 1

    # The walls, cut open along the plane unless asked otherwise.
    walls = OpenFOAMReader(FileName=foam)
    walls.MeshRegions = regions(walls, o["walls"] or wall_patches(case))
    walls.UpdatePipeline()
    b = walls.GetDataInformation().GetBounds()
    centre = [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2]
    size = max(b[1] - b[0], b[3] - b[2], b[5] - b[4])
    normal, origin = o["plane"] or ([0.0, 1.0, 0.0], centre)
    shown = walls
    if not o["surface"] and not o["whole"]:
        shown = Clip(Input=walls)
        shown.ClipType = "Plane"
        shown.ClipType.Origin = origin
        shown.ClipType.Normal = normal
        # Keep the half on the far side of the plane from the camera, or
        # with --front the near half.
        eye0 = o["eye"] or [0.0, 0.0, 0.0]
        side = sum((eye0[i] - origin[i]) * normal[i] for i in range(3))
        keep_positive = (side < 0) != o["front"]
        shown.Invert = 0 if keep_positive else 1
    if not o["walls_off"]:
        dw = Show(shown, view)
        edges(dw, 0.6, WALL_EDGE)
        dw.ColorArrayName = ["POINTS", ""]
        dw.DiffuseColor = WALL
        dw.AmbientColor = WALL

    if o["context"]:
        ctx = OpenFOAMReader(FileName=foam)
        ctx.MeshRegions = regions(ctx, o["context"])
        dx = Show(ctx, view)
        dx.SetRepresentationType("Surface")
        dx.ColorArrayName = ["POINTS", ""]
        dx.DiffuseColor = CONTEXT
        dx.AmbientColor = CONTEXT
        dx.Specular = 0.1

    if not o["surface"]:
        # The volume: whole cells along the plane, coloured by kind.
        vol = OpenFOAMReader(FileName=foam)
        # cellKind lives in 0/, which the reader skips by default; it only
        # lists the fields again after a reload.
        vol.SkipZeroTime = 0
        ReloadFiles(vol)
        vol.MeshRegions = ["internalMesh"]
        vol.CellArrays = ["cellKind"]
        vol.UpdatePipeline(0.0)
        cut = Slice(Input=vol)
        cut.SliceType = "Plane"
        cut.SliceType.Origin = origin
        cut.SliceType.Normal = normal
        cut.Crinkleslice = 1
        dc = Show(cut, view)
        edges(dc, 1.0)
        ColorBy(dc, ("CELLS", "cellKind"))
        lut = GetColorTransferFunction("cellKind")
        lut.InterpretValuesAsCategories = 1
        lut.Annotations = ["0", "hex core", "1", "prism layers", "2", "polyhedra"]
        lut.IndexedColors = HEX + LAYER + POLY
        if o["legend"]:
            dc.SetScalarBarVisibility(view, True)
            bar = GetScalarBar(lut, view)
            bar.Title = ""
            bar.ComponentTitle = ""
            bar.LabelColor = [0.15, 0.15, 0.2]
            bar.LabelFontSize = 26
            bar.WindowLocation = "Any Location"
            bar.Position = [0.02, 0.05]
            bar.ScalarBarLength = 0.22
            bar.ScalarBarThickness = 22
            bar.TextPosition = "Ticks left/bottom, annotations right/top"
            bar.DrawTickMarks = 0
            bar.DrawTickLabels = 0
            try:
                bar.DrawBackground = 1
                bar.BackgroundColor = [1.0, 1.0, 1.0, 0.85]
                bar.BackgroundPadding = 12.0
            except AttributeError:
                pass
        else:
            dc.SetScalarBarVisibility(view, False)

    at = o["at"] or centre
    eye = o["eye"] or [at[i] - 2.5 * size * normal[i] for i in range(3)]
    cam = view.GetActiveCamera()
    cam.SetFocalPoint(*at)
    cam.SetPosition(*eye)
    cam.SetViewUp(*o["up"])
    if o["ortho"]:
        view.CameraParallelProjection = 1
        cam.SetParallelScale(o["ortho"] / 2 * o["size"][1] / o["size"][0])
    else:
        view.CameraParallelProjection = 0
        cam.SetViewAngle(o["angle"])
    SaveScreenshot(o["out"], view, ImageResolution=list(o["size"]))


main()
