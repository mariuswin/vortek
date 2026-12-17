"""Screenshots of a mesh the way you would look at it in ParaView.

Run with ParaView's batch interpreter:

    pvbatch tools/snapshot.py <case dir> <out.png> [options]

Options:
    --normal x|y|z      clip plane normal (default z)
    --origin x,y,z      a point on the clip plane (default: the mesh centre)
    --at x,y,z          what the camera looks at (default: the origin)
    --width w           width of the view in model units (default: a third
                        of the mesh size)
    --size WxH          image size in pixels (default 1600x1000)
    --crinkle           show whole cells instead of cutting them

The clip cuts through the cells, the mesh is drawn as surface with edges,
and polyhedra are decomposed into tets the way ParaView does by default,
so a cell that OpenFOAM cannot cut up shows its holes here, as it would on
screen.
"""

import sys

from paraview.simple import (
    Clip,
    CreateView,
    GetActiveViewOrCreate,
    OpenFOAMReader,
    SaveScreenshot,
    Show,
)


def parse(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    opts = {"case": argv[1], "out": argv[2], "normal": "z", "origin": None, "at": None,
            "width": None, "size": (1600, 1000), "crinkle": False}
    it = iter(argv[3:])
    for a in it:
        if a == "--normal":
            opts["normal"] = next(it)
        elif a in ("--origin", "--at"):
            opts[a[2:]] = [float(v) for v in next(it).split(",")]
        elif a == "--width":
            opts["width"] = float(next(it))
        elif a == "--size":
            w, h = next(it).lower().split("x")
            opts["size"] = (int(w), int(h))
        elif a == "--crinkle":
            opts["crinkle"] = True
        else:
            sys.exit("unknown option " + a)
    return opts


def main():
    o = parse(sys.argv)
    foam = o["case"].rstrip("/") + "/case.foam"
    open(foam, "a").close()
    reader = OpenFOAMReader(FileName=foam)
    reader.MeshRegions = ["internalMesh"]
    reader.UpdatePipeline()
    b = reader.GetDataInformation().GetBounds()
    lo, hi = [b[0], b[2], b[4]], [b[1], b[3], b[5]]
    centre = [(l + h) / 2 for l, h in zip(lo, hi)]
    size = max(h - l for l, h in zip(lo, hi))
    axis = "xyz".index(o["normal"])
    normal = [0.0, 0.0, 0.0]
    normal[axis] = 1.0
    # Just off the middle: the middle is an octree plane, and a cut along
    # cell faces is hard to read.
    origin = o["origin"] or [c + (1e-4 * size if i == axis else 0) for i, c in enumerate(centre)]
    print("bounds", lo, hi, "size", size)
    at = o["at"] or origin
    width = o["width"] or size / 3

    clip = Clip(Input=reader)
    clip.ClipType = "Plane"
    clip.ClipType.Origin = origin
    clip.ClipType.Normal = normal
    clip.Crinkleclip = 1 if o["crinkle"] else 0
    # Keep the cells behind the plane and look at the cut from in front.
    clip.Invert = 1

    view = GetActiveViewOrCreate("RenderView")
    view.ViewSize = list(o["size"])
    view.OrientationAxesVisibility = 0
    view.Background = [1, 1, 1]
    try:
        view.UseColorPaletteForBackground = 0
    except AttributeError:
        pass
    d = Show(clip, view)
    d.SetRepresentationType("Surface With Edges")
    d.ColorArrayName = [None, ""]
    d.DiffuseColor = [0.85, 0.85, 0.82]
    d.AmbientColor = [0.85, 0.85, 0.82]
    d.EdgeColor = [0.1, 0.1, 0.5]

    # Look at the clip face from the side that was kept.
    cam = view.GetActiveCamera()
    eye = list(at)
    eye[axis] += size
    cam.SetFocalPoint(*at)
    cam.SetPosition(*eye)
    cam.SetViewUp(*([0, 0, 1] if axis != 2 else [0, 1, 0]))
    cam.SetParallelProjection(True)
    cam.SetParallelScale(width / 2 * o["size"][1] / o["size"][0])
    view.CameraParallelProjection = 1
    SaveScreenshot(o["out"], view, ImageResolution=list(o["size"]))


main()
