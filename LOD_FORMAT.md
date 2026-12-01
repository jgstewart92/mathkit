# MKLODP01 layer pack

One file holds any number of uniquely identified parts in input order. Each part has at least one level. Level zero is the quantized full mesh. Subsequent levels have strictly decreasing triangle counts. Counts include the triangles actually stored.

All integers are little-endian. All doubles are IEEE 754 binary64. Offsets are absolute byte positions from the start of the file. Records have the following byte layouts.

| Record | Bytes | Fields in file order |
| --- | ---: | --- |
| Vertex | 10 | uint16 q[3], int16 oct[2] |
| Cluster | 80 | uint32 first_vertex, nv, first_triangle, nt, then double center[3], radius, axis[3], min_dot |
| Level | 80 | uint64 clusters_off, vertices_off, indices_off, uint32 nc, nv, nt, reserved=0, double forward, reverse, bound, forward_bound, reverse_bound |
| Part | 72 | uint64 id, levels_off, nlevel, double lo[3], hi[3] |
| Footer | 64 | 8 ASCII bytes MKLODP01, uint64 file_size, parts_off, npart, 32 digest bytes |

Write each level as its cluster records, vertex records and uint16 triangle indices, then pad to the next 8-byte boundary with zeros. Each triangle takes three cluster-local indices in winding order. To find one vertex, add the cluster's first_vertex and the local index. The cluster's indices start at 3 × first_triangle. Each level's clusters consecutively cover both arrays and have at most 128 triangles. Write the part's level table immediately after its last level. Repeat for all parts, then append the part table and the footer. An empty layer is a single footer with both parts_off and npart zero. The SHA-256 digest covers every byte before its own 32 bytes, including offsets, padding and footer prefix. Its raw digest bytes are in ordinary SHA-256 output order.

The position box belongs to the part across all levels. Decode each uint16 as lo + (hi − lo) × (q / 65535), using the reference decoder in mk_lod_mesh.h for identical rounding. The two signed coordinates use folded octahedral encoding. Spheres and cones describe the decoded faces. The sphere is in model units. The cone's min_dot is the minimum allowed dot product with its axis. A min_dot of −1 disables rejection by the cone.

Forward and reverse measure the sampled directed distances from full to stored geometry and from stored to full, respectively. Both are in model units. Forward_bound and reverse_bound certify the two continuous surfaces in those directions. Bound covers both certificates and is the scalar error for screen-space selection. The checked reader requires finite nonnegative values and enforces all four inequalities. Rehashing a file with a falsely lowered bound still fails this check when either directed certificate exceeds the claimed bound. Independent verification of the certificates requires the original full mesh.

Use mk_lod_writer_begin on an empty binary stream at byte zero, mk_lod_writer_part once per part and mk_lod_writer_level once per measured level. Finish with mk_lod_writer_finish, mk_lod_writer_free and fclose. The writer only retains part records and the current part's level records. A diagnostic from any write makes that partial file unusable. To replace a published layer, generate a separate file and rename it after successful finish and close.

Pass the immutable bytes of a read-only mapping to mk_lod_pack_open. It scans the full file for SHA-256 and validates every table, cluster range and local index before exposing pointers. It requires an 8-byte-aligned base on a 64-bit little-endian host. The mapped bytes must outlive every returned view. Use mk_lod_packed_level to select by part and level index. The returned arrays point into the mapping. mk_lod_writer_view accepts these views directly and emits the same bytes given the same part and level sequence.

The SHA-256 implementation follows sections 4–6 of NIST FIPS 180-4. [Secure Hash Standard](https://doi.org/10.6028/NIST.FIPS.180-4)

Build one part with `mk_lod_build(V, nv, T, nt, max_levels, &mesh)`. Vertices are xyz triples and triangles use zero-based indices. Level zero is the full mesh after quantization. Each subsequent level asks the quadric decimator for half the preceding vertex count. A chain ends when it fits a single cluster, the decimator cannot reduce it further, or the requested count is reached. Cluster ordering follows the spatial BVH and each cluster passes through mk_vcache. Free a successful build with `mk_lod_mesh_free(&mesh)`.

The sampled symmetric Hausdorff distance is max(forward, reverse). The bake samples every source triangle centroid in both directions. Its conservative bound at level zero follows from pairing vertices before and after quantization. For a coarser level, each source triangle gets three witnesses on one target triangle, one witness per source corner. Interpolating these witnesses with the source point's barycentric weights gives a point on the target. The greatest of the three corner displacements therefore bounds the entire source triangle. The maximum over faces, padded for floating-point arithmetic, bounds that direction. A separate `mk_lod_verify` pass probes three interior points on each of up to 4096 stratified faces in each direction at each level. Bounds can be loose and can vary nonmonotonically with level. A viewer can inspect levels from coarsest to finest and choose the first whose projected bound fits its pixel tolerance.

The sphere bounds positions and the cone bounds face-normal directions. A perspective culler must include direction variation over the sphere. For an eye at distance d greater than the radius r, the view cone has half-angle asin(r/d). For an eye inside or touching the sphere, keep the cluster.

Garland and Heckbert derive the quadrics used by mk_dec in sections 4–5 of [Surface Simplification Using Quadric Error Metrics](https://www.cs.cmu.edu/~garland/Papers/quadrics.pdf). Johnson and Cohen describe the spatial bounding volume, average normal axis and extreme-angle cone in sections 2–3 of [Spatialized Normal Cone Hierarchies](https://www2.cs.utah.edu/gdc/publications/papers/johnsonI3D2001.pdf). The fixed cluster size and BVH partition are implementation choices. Signed 16-bit coordinate pairs use the L1 octahedron projection and unfolding in section 5 of [On Floating-Point Normal Vectors](https://doi.org/10.1111/j.1467-8659.2010.01737.x).
