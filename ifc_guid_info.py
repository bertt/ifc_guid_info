"""
Command line tool that, given an IFC file and a GUID (GlobalId), shows the
attributes and geometry properties (position x,y,z and bounding box
dimensions dx,dy,dz) of that element.

Usage:
    python ifc_guid_info.py <ifc_file> <guid>

Example:
    python ifc_guid_info.py 01_batiment_v_6_R3.ifc 1XyZ...GUID...
"""

import argparse
import sys

import numpy as np

import ifcopenshell
import ifcopenshell.geom
import ifcopenshell.util.placement


def print_attributes(element):
    """Print all direct attributes of the IFC element.

    Attributes are fetched one by one (instead of via get_info()) because
    some IFC files omit optional trailing attributes entirely (instead of
    writing them as '$'), which would make get_info() raise a RuntimeError.
    """
    print("=" * 60)
    print("ATTRIBUTES")
    print("=" * 60)
    print(f"{'id':20s}: {element.id()}")
    print(f"{'type':20s}: {element.is_a()}")
    for i in range(len(element)):
        try:
            name = element.attribute_name(i)
        except Exception:
            name = f"attribute_{i}"
        try:
            value = element[i]
        except Exception:
            value = "<not available in this file>"
        # Avoid printing full sub-entities; show a short summary instead
        # of the full object structure.
        if hasattr(value, "is_a"):
            value = f"#{value.id()}={value.is_a()}"
        print(f"{name:20s}: {value}")

    # Show property sets and quantity sets (if present) separately.
    if hasattr(element, "IsDefinedBy"):
        for rel in element.IsDefinedBy or []:
            if rel.is_a("IfcRelDefinesByProperties"):
                pset = rel.RelatingPropertyDefinition
                if pset.is_a("IfcPropertySet"):
                    print(f"\n-- Pset: {pset.Name} --")
                    for prop in pset.HasProperties or []:
                        val = getattr(prop, "NominalValue", None)
                        val = val.wrappedValue if val is not None else None
                        print(f"  {prop.Name:30s}: {val}")
                elif pset.is_a("IfcElementQuantity"):
                    print(f"\n-- Quantities: {pset.Name} --")
                    for q in pset.Quantities or []:
                        for attr in (
                            "LengthValue",
                            "AreaValue",
                            "VolumeValue",
                            "WeightValue",
                            "CountValue",
                        ):
                            if hasattr(q, attr):
                                print(f"  {q.Name:30s}: {getattr(q, attr)}")
                                break


def get_instance_info(ifc_file, element):
    """Determine whether the element is an instance of shared geometry.

    In IFC, reused geometry (e.g. a solar panel placed multiple times in
    the model) is typically modeled with an IfcRepresentationMap that is
    shared by multiple IfcProduct elements via an IfcMappedItem. If the
    IfcMappedItem of this element (or of its type/style) is used by more
    than one IfcMappedItem, the element is an instance.

    Returns a tuple (is_instance, instance_count, own_mapped_items):
      - is_instance: bool
      - instance_count: int, how many times the shared geometry is used
      - own_mapped_items: list of IfcMappedItem entities that are directly
        part of this element's own Representation (if any). These hold the
        instance-specific transformation (rotation, scale, translation
        relative to the shared IfcRepresentationMap).
    """
    mapping_sources = set()
    own_mapped_items = []

    def collect_mapping_sources(representation, own):
        if representation is None:
            return
        for rep in getattr(representation, "Representations", []) or []:
            for item in getattr(rep, "Items", []) or []:
                if item.is_a("IfcMappedItem"):
                    mapping_sources.add(item.MappingSource)
                    if own:
                        own_mapped_items.append(item)

    # Representation directly on the element.
    collect_mapping_sources(getattr(element, "Representation", None), own=True)

    # Representation via an associated type object (e.g. IfcWindowStyle,
    # IfcTypeProduct), which is also a common way to share geometry.
    if hasattr(element, "IsTypedBy"):
        for rel in element.IsTypedBy or []:
            type_obj = rel.RelatingType
            # A type's RepresentationMaps is directly a list of
            # IfcRepresentationMap (not an IfcProductRepresentation).
            for rep_map in getattr(type_obj, "RepresentationMaps", []) or []:
                mapping_sources.add(rep_map)

    if not mapping_sources:
        return False, 0, own_mapped_items

    max_count = 0
    for source in mapping_sources:
        used_by = [
            inv for inv in ifc_file.get_inverse(source) if inv.is_a("IfcMappedItem")
        ]
        max_count = max(max_count, len(used_by))

    return max_count > 1, max_count, own_mapped_items


def matrix_to_translation_scale_rotation(matrix):
    """Decompose a 4x4 transformation matrix into translation, scale and
    rotation angles (roll, pitch, yaw in degrees).

    Rotation convention: R = Rz(yaw) * Ry(pitch) * Rx(roll) (intrinsic
    ZYX rotation, the common roll/pitch/yaw convention).
    """
    translation = matrix[0:3, 3]

    axes = matrix[0:3, 0:3]
    scale = np.array([np.linalg.norm(axes[:, i]) for i in range(3)])

    # Normalize the rotation matrix by dividing out the scale.
    rotation = axes.copy()
    for i in range(3):
        if scale[i] != 0:
            rotation[:, i] = rotation[:, i] / scale[i]

    pitch = -np.arcsin(np.clip(rotation[2, 0], -1.0, 1.0))
    roll = np.arctan2(rotation[2, 1], rotation[2, 2])
    yaw = np.arctan2(rotation[1, 0], rotation[0, 0])

    return translation, scale, np.degrees([roll, pitch, yaw])


def print_instance_info(ifc_file, element):
    """Print whether the element is an instance (shared geometry) or not.

    If it is an instance, also print the transformation matrix of this
    specific instance (world coordinates: ObjectPlacement combined with
    the IfcMappedItem transformation), along with the derived translation,
    scale and rotation angles (roll, pitch, yaw).
    """
    print()
    print("=" * 60)
    print("INSTANCE")
    print("=" * 60)
    is_instance, count, own_mapped_items = get_instance_info(ifc_file, element)
    if count == 0:
        print("No shared geometry (IfcMappedItem) found for this element.")
        return
    if not is_instance:
        print("This element is NOT an instance: the geometry is not shared with other elements.")
        return

    print(f"This element IS an instance: the geometry is reused {count}x.")

    if not own_mapped_items:
        print("No instance-specific IfcMappedItem found to compute the transformation.")
        return

    placement_matrix = np.eye(4)
    placement = getattr(element, "ObjectPlacement", None)
    if placement is not None:
        try:
            placement_matrix = ifcopenshell.util.placement.get_local_placement(placement)
        except Exception as exc:
            print(f"Warning: ObjectPlacement could not be determined ({exc})")

    for idx, mapped_item in enumerate(own_mapped_items, start=1):
        try:
            item_matrix = ifcopenshell.util.placement.get_mappeditem_transformation(mapped_item)
        except Exception as exc:
            print(f"Could not determine transformation of IfcMappedItem #{mapped_item.id()}: {exc}")
            continue

        world_matrix = placement_matrix @ item_matrix

        label = "" if len(own_mapped_items) == 1 else f" ({idx})"
        print(f"\nTransformation matrix{label} (world coordinates):")
        for row in world_matrix:
            print("  [" + ", ".join(f"{v:12.5f}" for v in row) + "]")

        translation, scale, (roll, pitch, yaw) = matrix_to_translation_scale_rotation(world_matrix)
        print(f"Translation (x,y,z)      : {translation[0]:.3f}, {translation[1]:.3f}, {translation[2]:.3f}")
        print(f"Scale (sx,sy,sz)         : {scale[0]:.5f}, {scale[1]:.5f}, {scale[2]:.5f}")
        print(f"Rotation roll,pitch,yaw  : {roll:.3f}°, {pitch:.3f}°, {yaw:.3f}° (degrees, ZYX convention)")


def print_geometry(ifc_file, element):
    """Compute and print position (x,y,z) and dimensions (dx,dy,dz) of the element."""
    print()
    print("=" * 60)
    print("GEOMETRY")
    print("=" * 60)

    # Position from ObjectPlacement (local placement in the IFC tree).
    placement = getattr(element, "ObjectPlacement", None)
    if placement is not None:
        try:
            matrix = ifcopenshell.util.placement.get_local_placement(placement)
            x, y, z = matrix[0][3], matrix[1][3], matrix[2][3]
            print(f"Position (ObjectPlacement) x,y,z: {x:.3f}, {y:.3f}, {z:.3f}")
        except Exception as exc:
            print(f"Position (ObjectPlacement): could not be determined ({exc})")
    else:
        print("Position (ObjectPlacement): no ObjectPlacement present")

    # Bounding box from the actual geometry (so including the position in
    # world coordinates and the true dimensions).
    if not element.is_a("IfcProduct") or element.Representation is None:
        print("No geometric representation present for this element.")
        return

    settings = ifcopenshell.geom.settings()
    settings.set(settings.USE_WORLD_COORDS, True)

    try:
        shape = ifcopenshell.geom.create_shape(settings, element)
    except Exception as exc:
        print(f"Could not generate geometry: {exc}")
        return

    verts = shape.geometry.verts
    xs = verts[0::3]
    ys = verts[1::3]
    zs = verts[2::3]

    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    min_z, max_z = min(zs), max(zs)

    dx = max_x - min_x
    dy = max_y - min_y
    dz = max_z - min_z

    print(f"Bounding box min (x,y,z): {min_x:.3f}, {min_y:.3f}, {min_z:.3f}")
    print(f"Bounding box max (x,y,z): {max_x:.3f}, {max_y:.3f}, {max_z:.3f}")
    print(f"Dimensions dx,dy,dz     : {dx:.3f}, {dy:.3f}, {dz:.3f}")


def main():
    parser = argparse.ArgumentParser(
        description="Show attributes and geometry of an IFC element based on GUID."
    )
    parser.add_argument("ifc_file", help="Path to the IFC file")
    parser.add_argument("guid", help="GlobalId (GUID) of the IFC element")
    args = parser.parse_args()

    try:
        ifc_file = ifcopenshell.open(args.ifc_file)
    except Exception as exc:
        print(f"Could not open IFC file: {exc}", file=sys.stderr)
        sys.exit(1)

    element = ifc_file.by_guid(args.guid)
    if element is None:
        print(f"No element found with GUID: {args.guid}", file=sys.stderr)
        sys.exit(1)

    print(f"Element: {element.is_a()} (#{element.id()})")
    print(f"Name   : {getattr(element, 'Name', None)}")
    print()

    print_attributes(element)
    print_instance_info(ifc_file, element)
    print_geometry(ifc_file, element)


if __name__ == "__main__":
    main()
