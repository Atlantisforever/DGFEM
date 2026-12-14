# -*- coding: utf-8 -*-
"""Build an editable Abaqus geometry gallery with illustrative dimensions in mm."""
from math import pi, sqrt
from builtins import sum
import os
import sys

from abaqus import mdb, session
from abaqusConstants import (
    DEFORMABLE_BODY, OFF, PNG, SHADED, THREE_D,
)
import part
import sketch


def polygon(sketch, points, closed=True):
    ends = points[1:] + points[:1] if closed else points[1:]
    for start, end in zip(points, ends):
        sketch.Line(point1=start, point2=end)


def rectangle(sketch, x0, y0, x1, y1):
    sketch.rectangle(point1=(x0, y0), point2=(x1, y1))


def circle(sketch, radius):
    sketch.CircleByCenterPerimeter(center=(0.0, 0.0), point1=(radius, 0.0))


def make_part(model, name, profile, feature, **options):
    sketch = model.ConstrainedSketch(name='Profile', sheetSize=400.0)
    profile(sketch)
    part = model.Part(name=name, dimensionality=THREE_D, type=DEFORMABLE_BODY)
    getattr(part, feature)(sketch=sketch, **options)
    del model.sketches[sketch.name]
    return part


def truss(sketch):
    polygon(sketch, [(0, 0), (80, 0), (160, 0), (120, 50), (40, 50)])
    polygon(sketch, [(40, 50), (80, 0), (120, 50)], closed=False)


def i_section(sketch):
    polygon(sketch, [
        (-30, -40), (30, -40), (30, -32), (4, -32), (4, 32), (30, 32),
        (30, 40), (-30, 40), (-30, 32), (-4, 32), (-4, -32), (-30, -32),
    ])


def box_section(sketch):
    rectangle(sketch, -30, -25, 30, 25)
    rectangle(sketch, -25, -20, 25, 20)


def holed_plate(sketch):
    rectangle(sketch, -75, -45, 75, 45)
    circle(sketch, 22)


def cone(sketch):
    sketch.ConstructionLine(point1=(0, -20), point2=(0, 120))
    sketch.Line(point1=(50, 0), point2=(24, 90))


def dome(sketch):
    sketch.ConstructionLine(point1=(0, -20), point2=(0, 100))
    sketch.Arc3Points(point1=(60, 0), point2=(0, 60),
                      point3=(60 / sqrt(2), 60 / sqrt(2)))


def pipe(sketch):
    circle(sketch, 34)
    circle(sketch, 26)


def check_size(part, array_name, quantity):
    entities = getattr(part, array_name)
    actual = sum(entity.getSize(printResults=OFF) for entity in entities)
    if abs(actual - quantity) > max(0.01, quantity * 1e-5):
        raise RuntimeError('%s %s: expected %.6g, got %.6g' %
                           (part.name, array_name, quantity, actual))
    print('%s: %d %s, total %.6g' % (part.name, len(entities), array_name, actual))


def main():
    output = os.path.abspath(sys.argv[-1]) if os.path.isdir(sys.argv[-1]) else os.getcwd()
    model = mdb.Model(name='Geometry-Gallery')
    examples = [
        ('01-Straight-beam', lambda s: s.Line(point1=(0, 0), point2=(150, 0)),
         'BaseWire', {}, 'edges', 150),
        ('02-Plane-truss', truss, 'BaseWire', {}, 'edges', 240 + 4 * sqrt(4100)),
        ('03-I-beam', i_section, 'BaseSolidExtrude', dict(depth=150),
         'cells', (2 * 60 * 8 + 64 * 8) * 150),
        ('04-Box-beam', box_section, 'BaseSolidExtrude', dict(depth=150),
         'cells', (60 * 50 - 50 * 40) * 150),
        ('05-Flat-plate', lambda s: rectangle(s, -75, -45, 75, 45),
         'BaseShell', {}, 'faces', 150 * 90),
        ('06-Plate-with-hole', holed_plate, 'BaseShell', {}, 'faces',
         150 * 90 - pi * 22**2),
        ('07-Cylindrical-panel', lambda s: s.Arc3Points(
            point1=(-60, 0), point2=(60, 0), point3=(0, 60)),
         'BaseShellExtrude', dict(depth=120), 'faces', pi * 60 * 120),
        ('08-Conical-shell', cone, 'BaseShellRevolve', dict(angle=360),
         'faces', pi * (50 + 24) * sqrt(90**2 + 26**2)),
        ('09-Hemispherical-shell', dome, 'BaseShellRevolve', dict(angle=360),
         'faces', 2 * pi * 60**2),
        ('10-Folded-plate', lambda s: polygon(
            s, [(-65, 20), (-30, 0), (30, 0), (65, 20)], closed=False),
         'BaseShellExtrude', dict(depth=130), 'faces', (60 + 2 * sqrt(1625)) * 130),
        ('11-Solid-block', lambda s: rectangle(s, -55, -35, 55, 35),
         'BaseSolidExtrude', dict(depth=55), 'cells', 110 * 70 * 55),
        ('12-Thick-walled-pipe', pipe, 'BaseSolidExtrude', dict(depth=115),
         'cells', pi * (34**2 - 26**2) * 115),
    ]
    parts = []
    for name, profile, feature, options, array, measure in examples:
        geometry = make_part(model, 'G' + name, profile, feature, **options)
        check_size(geometry, array, measure)
        parts.append(geometry)

    del mdb.models['Model-1']
    mdb.saveAs(pathName=os.path.join(output, 'structure_geometry.cae'))

    preview_dir = os.path.join(os.getcwd(), 'previews')
    if not os.path.isdir(preview_dir):
        os.makedirs(preview_dir)
    viewport = session.Viewport(name='Geometry Gallery', width=117, height=84)
    viewport.viewportAnnotationOptions.setValues(
        triad=OFF, legend=OFF, title=OFF, state=OFF, annotations=OFF,
    )
    viewport.partDisplay.geometryOptions.setValues(datumAxes=OFF, datumPlanes=OFF)
    viewport.partDisplay.setValues(renderStyle=SHADED)
    session.printOptions.setValues(vpDecorations=OFF, vpBackground=OFF)
    session.pngOptions.setValues(imageSize=(720, 510))
    front_views = {'01-Straight-beam', '02-Plane-truss', '05-Flat-plate',
                   '06-Plate-with-hole'}
    for geometry in parts:
        name = geometry.name[1:]
        viewport.setValues(displayedObject=geometry)
        viewport.view.setValues(session.views['Front' if name in front_views else 'Iso'])
        viewport.view.fitView()
        session.printToFile(fileName=os.path.join(preview_dir, name),
                            format=PNG, canvasObjects=(viewport,))


if __name__ == '__main__':
    main()
