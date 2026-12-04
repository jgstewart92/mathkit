# LOD layer packs

Read the eight-byte magic in the last 64 bytes. `MKLODP01` stores clustered display levels. `MKLODP02` adds an original-order indexed mesh at level zero of one or more parts. Both use the same part table, level table, footer layout, digest coverage and byte order. A writer that uses only clustered levels produces revision 1, including the empty pack.

## Revision 1 and clustered levels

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

## Revision 2 and the original mesh

Each part may choose its own position format. The uint32 at byte 36 of the level record (`reserved` in C) selects the mode. Zero means the clustered layout above and is valid at any level. The three indexed modes below belong at level zero. Each stores every input vertex once, including unused vertices, followed by the original triangle indices in their original order and winding. The arrays alone are sufficient to reconstruct the mesh. Shared indices, coincident vertices and distinct signed zeros in exact input keep their identities. Later levels can use the existing clustered layout and its independent surface certificates.

| Mode | Value | Vertices | Triangle |
| --- | ---: | --- | --- |
| `MK_LOD_EXACT32` | 1 | 3 IEEE 754 binary32 values, 12 bytes | 3 uint32 indices |
| `MK_LOD_QUANTIZED` | 2 | 3 unsigned grid codes, 6–12 bytes | 3 uint32 indices |
| `MK_LOD_EXACT64` | 3 | 3 IEEE 754 binary64 values, 24 bytes | 3 uint32 indices |

For an indexed level, `nc` is zero. At `clusters_off` write a 24-byte precision record aligned to eight bytes. Its first three bytes give the x, y and z widths in bits. The next five bytes are zero. At offsets 8 and 16 are binary64 values for the requested largest displacement and the measured largest displacement, both in model units. Exact modes set all these fields to zero. At `vertices_off`, immediately after the precision record, write the vertices. Write zero bytes to the next four-byte boundary and place the triangles there, at `indices_off`. Indices start at zero and must be less than `nv`. Pad to eight bytes with zeros. The remaining tables and the footer follow revision 1, with `MKLODP02` as the magic. A revision 2 file must contain at least one indexed level.

For quantized vertices, concatenate the x, y and z codes, least significant bit first within each code and each byte. Start each vertex on a new byte and zero its unused high bits. Each axis width is 16 through 32 inclusive. Let `N = 2^bits − 1` and `s = hi − lo`. Encode the nearest integer to `((x − lo) / s) × N`, choosing the larger code on a tie. A flat axis uses zero and both ends of a nonflat axis are explicit codes 0 and N. Decode those endpoints directly. For interior codes at or below N/2 use `lo + (code / N) × s`; above N/2 use `hi − ((N − code) / N) × s`. The reference encoder and decoder use binary64, round to nearest and separate operations (`-ffp-contract=off`).

The writer starts each axis at 16 bits. In ideal arithmetic the maximum displacement on one axis is half the spacing, `s / (2 × N)`. It increases the width of the longest reducible half-spacing until the Euclidean length of the three half-spacings fits the request. Then it encodes and decodes every original vertex. If floating-point rounding takes a vertex beyond the limit, it widens the axis with the largest remaining reducible displacement and repeats the measurement. It refuses a nonpositive or nonfinite tolerance, an unrepresentable box-wide request, or an actual excess at the width limit. A finite coordinate outside the part box and a nonfinite coordinate are both errors. Box side lengths must fit in binary64.

The stored measurement is the largest Euclidean distance from an original vertex to its decoded counterpart, rounded outward. The three fields `bound`, `forward_bound` and `reverse_bound` equal that value. The indexed layout reserves the two centroid sample fields at zero. The bound covers both triangle surfaces because matching points in a triangle have the same nonnegative barycentric weights summing to one. Their displacement is a weighted sum of the three corner displacements and its length cannot exceed the largest corner displacement. A positive bound on displacement alone cannot certify a gap or a crossing.

### Writing and reading

```c
/* f is an empty binary stream. xyz is float[3*nv], triangles is uint32_t[3*nt].
   lo and hi are doubles enclosing all xyz, including unreferenced vertices. */
mk_lod_writer w = {0};
const char *e = mk_lod_writer_begin(&w, f);
if (!e) e = mk_lod_writer_part(&w, id, lo, hi);
if (!e) e = mk_lod_writer_exact32(&w, xyz, nv, triangles, nt);
if (!e) e = mk_lod_writer_finish(&w);
mk_lod_writer_free(&w);
/* Check e and fclose(f) before publishing the file. */
```

For binary64 sources, call `mk_lod_writer_exact64` with the same arguments. To set a finite positive tolerance, use `mk_lod_writer_quantized(&w, doubles, nv, triangles, nt, tolerance)`. It measures before writing the payload and encodes from the same immutable input again in bounded chunks. An indexed input refusal permits a corrected call on the same writer. An I/O failure invalidates the partial stream. Further calls to `mk_lod_writer_level` can append coarser clustered levels built and measured by `mk_lod_build` against that same original mesh. Their codes are relative to the box `mk_lod_build` recorded, so such a part must use that mesh's `lo` and `hi` (the bounds of all its vertices) as its box: a wider box shifts every clustered vertex, the writer and reader cannot tell, and only `mk_lod_verify_packed` refuses the part.

Open an aligned, immutable mapping of either revision with `mk_lod_pack_try_open`, which leaves an existing view untouched on failure. `mk_lod_pack_open` keeps its revision 1 contract: it refuses a revision 2 pack, so every level it exposes is clustered, and it clears the output on failure. Both return NULL on success and check the SHA-256, byte ranges, padding, modes, error fields and indices. `pack.version` is 1 or 2. In `mk_lod_packed_level`, indexed views expose `positions`, `indices32` and `precision`; clustered views expose `vertices`, `indices` and `clusters`. Select the mode before using a typed pointer. For either layout, `mk_lod_packed_position(view, i, xyz)` reads one vertex as doubles and `mk_lod_packed_triangle(view, i, tri)` reads a triangle as indices into that level's vertex array. Both return zero on success. The lifetime of every pointer is the lifetime of the mapping.

`mk_lod_writer_view` copies a validated view, including its recorded measurement, without needing the original coordinates. Preserve the part box when copying quantized bytes. Use `mk_lod_verify_packed(V, nv, T, nt, &pack, part_index)` with the originals to check the measured displacement, exact coordinates, indices and any coarser surface bounds. For exact binary32, widen the original float values to double. The source-aware verifier checks clustered levels using the same surface probes as `mk_lod_verify`.
