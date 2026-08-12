# IFC GUID Info

A command-line tool that, given an IFC file and a GlobalId (GUID), prints the
attributes, instancing status, and geometry properties of the matching IFC
element.

## Description

`ifc_guid_info.py` looks up a single IFC element by its GUID and reports:

- All direct attributes of the element (id, type, name, and IFC-specific
  fields), plus any attached property sets (`Pset_*`) and quantity sets
  (`IfcElementQuantity`).
- Whether the element is an **instance** of shared geometry — i.e. whether
  its shape is reused across multiple placements in the model (for example a
  solar panel type that is placed dozens of times on a roof) — and, if so,
  its instance-specific transformation.
- The element's world position (from `ObjectPlacement`) and bounding box
  dimensions (`dx`, `dy`, `dz`) computed from its actual geometry.

## Installation

Requires Python 3 with the following packages:

- [`ifcopenshell`](https://ifcopenshell.org/) (including `ifcopenshell.geom`
  and `ifcopenshell.util.placement`)
- `numpy`

Install dependencies with:

```bash
pip install ifcopenshell numpy
```

> Note: `ifcopenshell` wheels are platform/Python-version specific. If
> `pip install ifcopenshell` doesn't find a wheel for your environment (for
> example if you're using a Python distribution bundled with other software,
> such as QGIS), download a matching build from the
> [ifcopenshell releases page](https://ifcopenshell.org/) or use a Python
> environment for which prebuilt wheels are available.

## Usage

```bash
python ifc_guid_info.py <ifc_file> <guid>
```

**Arguments:**

| Argument   | Description                                |
|------------|---------------------------------------------|
| `ifc_file` | Path to the IFC file to inspect             |
| `guid`     | The GlobalId (GUID) of the element to look up |

**Example:**

```bash
python ifc_guid_info.py 01_batiment_v_6_R3.ifc 01FFOBwqX9RgPe4ku_GrVF
```

## Features

### 1. Attributes

Prints every direct attribute of the element (read one by one, so the tool
keeps working even on IFC files that omit trailing optional attributes
instead of writing them as `$`). Also prints any `IfcPropertySet` properties
and `IfcElementQuantity` quantities attached via `IsDefinedBy`.

### 2. Instance detection

Many IFC elements that appear repeatedly in a model (e.g. windows, solar
panels, fasteners) are not modeled as fully independent geometry — instead,
they share one `IfcRepresentationMap` through an `IfcMappedItem`, so the
shape is only stored once and reused at multiple placements.

The tool determines whether the element's GUID refers to such a shared
shape by:

1. Collecting the `IfcMappedItem`/`IfcRepresentationMap` used by the
   element's own `Representation`, and (if applicable) by its assigned type
   object (e.g. `IfcWindowStyle`, `IfcTypeProduct`).
2. Counting how many `IfcMappedItem` entities in the whole file reference
   that same `IfcRepresentationMap`.
3. If that count is greater than 1, the element **is an instance** — the
   count is also reported (how many times the shape is reused).

If the element is an instance, the tool additionally prints:

- **Transformation matrix** — the full 4x4 transformation matrix in world
  coordinates. This matrix is obtained directly from the geometry engine
  (`ifcopenshell.geom`, with `USE_WORLD_COORDS` disabled) rather than
  manually combining `ObjectPlacement` with the `IfcMappedItem`
  transformation, so it reflects the exact local-to-world transform that
  was actually applied to generate the element's geometry.
- **Translation (x, y, z)** — the origin of the instance in world
  coordinates, extracted from the last column of the matrix.
- **Scale (sx, sy, sz)** — the length of each of the matrix's three axis
  columns, i.e. how much the shared geometry is scaled along each local
  axis for this instance.
- **Rotation angles (roll, pitch, yaw)** — see below.
- **Local origin** — the minimum corner of the shape's own bounding box,
  expressed in the local/body coordinate system of the shared
  `IfcRepresentationMap` (i.e. before the instance transformation is
  applied). This shows how far the actual geometry sits away from the
  representation's local `(0, 0, 0)` origin — useful because the matrix's
  translation is the origin of the local coordinate system, not
  necessarily the position of the geometry itself. For example, if the
  local origin is `(x, y, 3.979)` and the matrix translation is
  `(..., ..., 65.382)`, the geometry's actual world bounding box starts at
  roughly `65.382 + 3.979 = 69.361`.

### 3. Rotation angles (roll, pitch, yaw)

The 3x3 rotation part of the transformation matrix (after dividing out
scale) is decomposed into three Euler/Tait-Bryan angles, following the
**ZYX convention** (also known as aerospace/yaw-pitch-roll convention):

```
R = Rz(yaw) · Ry(pitch) · Rx(roll)
```

Applied to a vector, this means the rotations are conceptually composed in
the following order:

1. **Roll** — rotation about the local **X axis**.
2. **Pitch** — rotation about the local **Y axis**.
3. **Yaw** — rotation about the local **Z axis**, applied last.

"ZYX" refers to the order in which the individual rotation matrices are
multiplied (Z outermost, X innermost). The angles are extracted with the
standard closed-form ZYX decomposition:

```python
pitch = -arcsin(R[2, 0])
roll  = arctan2(R[2, 1], R[2, 2])
yaw   = arctan2(R[1, 0], R[0, 0])
```

All angles are reported in **degrees**. Note that this is only one of
several possible Euler angle conventions (others include XYZ, ZXY, etc.),
so the ZYX convention is explicitly labeled in the output to avoid
ambiguity when comparing against other tools.

**Gimbal lock:** when `pitch` is exactly (or very close to) ±90°, `cos(pitch)`
is 0 and the standard formulas above degenerate to `arctan2(0, 0)`, making
`roll` and `yaw` individually indeterminate — only their combination is
mathematically defined by the matrix. In that case the tool follows the
common convention of fixing `roll` to `0°` and folding the entire rotation
into `yaw`, computed instead from the matrix's remaining off-diagonal
terms. This avoids silently reporting `yaw = 0°` when the rotation clearly
isn't zero.

### 4. Geometry

Prints:

- The position (`x, y, z`) derived from the element's `ObjectPlacement`.
- The bounding box (`min`, `max`) and dimensions (`dx, dy, dz`) computed from
  the element's actual world-space geometry, generated via
  `ifcopenshell.geom`.

## Sample output

```
Element: IfcWindow (#3773)
Name   : Wallmounted Longlight_LOD 200-400_v.2.07:Default:2419497

============================================================
ATTRIBUTES
============================================================
...

============================================================
INSTANCE
============================================================
This element IS an instance: the geometry is reused 6x.

Transformation matrix (world coordinates, from geometry):
  [     0.57507,     -0.81810,      0.00000, 1351138.98009]
  [     0.81810,      0.57507,      0.00000, 6240394.70290]
  [     0.00000,      0.00000,      1.00000,     65.38200]
  [     0.00000,      0.00000,      0.00000,      1.00000]
Translation (x,y,z)      : 1351138.980, 6240394.703, 65.382
Scale (sx,sy,sz)         : 1.00000, 1.00000, 1.00000
Rotation roll,pitch,yaw  : 0.000°, -0.000°, 54.895° (degrees, ZYX convention)
Local origin (bounding box min, local coords of shared representation): -0.011, -1.764, 3.979

============================================================
GEOMETRY
============================================================
Position (ObjectPlacement) x,y,z: 1351138.980, 6240394.703, 65.382
Bounding box min (x,y,z): 1351138.930, 6240393.679, 69.361
Bounding box max (x,y,z): 1351145.079, 6240401.357, 70.911
Dimensions dx,dy,dz     : 6.149, 7.677, 1.550
```
