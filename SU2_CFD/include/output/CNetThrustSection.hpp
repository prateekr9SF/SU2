#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

namespace NetThrustSection {

/*--- Basic Cartesian geometric types ---*/

// A Cartesian point or vector: {x, y, z}, in mesh coordinates.
using Vec = std::array<double, 3>;

// Unique intersection-vertex identity, independent of the MPI partition:
// {min(global node ID), max(global node ID)} identifies a cut mesh edge.
// A mesh node lying exactly on the plane is identified by {ID, ID}.
using Key = std::array<unsigned long, 2>;

// Vector joining b to a; used to form displacements and plane distances.
inline Vec Sub(const Vec& a, const Vec& b) {

    return {{
        a[0] - b[0],
        a[1] - b[1],
        a[2] - b[2]
    }};
}

// Scalar product, used for signed distances and in-plane projections.
inline double Dot(const Vec& a, const Vec& b) {

    return a[0] * b[0]
         + a[1] * b[1]
         + a[2] * b[2];
}

// Vector product, used for plane bases and triangle area calculations.
inline Vec Cross(const Vec& a, const Vec& b) {

    return {{
        a[1]*b[2] - a[2]*b[1],
        a[2]*b[0] - a[0]*b[2],
        a[0]*b[1] - a[1]*b[0]
    }};
}

// Normalize a nonzero, finite vector to unit length.
inline Vec Unit(const Vec& a) {

    const auto l = std::sqrt(Dot(a, a));

    if (!(l > 0.0) || !std::isfinite(l))
        throw std::runtime_error("Invalid plane normal.");

    return {{
        a[0]/l,
        a[1]/l,
        a[2]/l
    }};
}

/*--- Cached geometric data used during the thrust integration ---*/

/*!
 * \brief An intersection vertex and its interpolation stencil.
 *
 * No new CFD nodes are created. The point lies on an existing mesh edge,
 * and any primitive variable q can be interpolated from its two endpoints:
 *
 *     q_cut = (1 - t) * q(local0) + t * q(local1).
 *
 * The same stencil is used at every flow iteration for a stationary mesh.
 */
struct Vertex {

    unsigned long local0, local1;  // Endpoint indices in this rank's mesh.

    Key key;                       // Global identity of the cut edge or node.

    double t;                      // Edge interpolation fraction, in [0, 1].

    Vec pos;                       // Cartesian coordinates of the intersection.
};

// One integration triangle inside the plane; its area is used in quadrature.
struct Triangle {

    std::array<Vertex, 3> vertices;  // Three cached edge interpolation stencils.

    double area;                     // Physical area in square mesh-length units.
};

// Cross-section of one volume element. Its vertices are ordered
// circumferentially before the polygon is subdivided into triangles.
struct Polygon {

    unsigned long id;               // Global ID of the intersected volume element.

    std::vector<Vertex> vertices;

    std::vector<Triangle> triangles;

    double area = 0.0;
};

// A complete nozzle integration section assembled by CFlowOutput.
// Each MPI rank retains only its owned integration triangles; area stores
// the globally reduced area of the selected nozzle section.
struct Section {

    Vec normal = {{1.0, 0.0, 0.0}};     // Downstream-oriented unit plane normal.

    std::vector<Triangle> triangles;

    double area = 0.0;
};

/*--- Integrated sectional flow quantities ---*/

/*!
 * \brief Flow quantities integrated over an engine section.
 *
 * This structure stores the instantaneous integral quantities
 * evaluated using the cached geometric integration triangles.
 *
 * Unlike Section, which contains stationary geometric data,
 * these quantities are recomputed whenever the flow solution
 * is updated and engine performance is evaluated.
 *
 * All fluxes use a downstream-oriented unit normal.
 *
 * The scalar type is templated to support both passive double
 * precision calculations and SU2's active su2double type.
 */

template <typename Scalar>
struct SectionFlow {

    /*--- Mass transport ---*/

    // Mass flow rate:
    // Integral of rho * Vn over the section [kg/s].
    Scalar massFlow = 0.0;


    /*--- Momentum transport ---*/

    // Cartesian momentum flux components:
    // Integral of rho * Vn * V_i over the section [N].
    std::array<Scalar, 3> momentumFlux =
        {{0.0, 0.0, 0.0}};


    /*--- Pressure contribution ---*/

    // Cartesian pressure force components:
    // Integral of (p - p_inf) * n_i over the section [N].
    std::array<Scalar, 3> pressureForce =
        {{0.0, 0.0, 0.0}};


    /*--- Thermodynamic transport ---*/

    // Mass-weighted total temperature integral:
    // Integral of rho * Vn * Tt over the section [kg K/s].
    Scalar totalTemperatureFlux = 0.0;

    // Mass-weighted total pressure integral:
    // Integral of rho * Vn * Pt over the section [kg Pa/s].
    Scalar totalPressureFlux = 0.0;

    // Total enthalpy flux:
    // Integral of rho * Vn * ht over the section [W].
    Scalar totalEnthalpyFlux = 0.0;


    /*--- Mechanical energy transport ---*/

    // Kinetic energy flux:
    // Integral of 0.5 * rho * Vn * |V|^2 over the section [W].
    Scalar kineticEnergyFlux = 0.0;

    // Kinetic energy flux following ideal isentropic
    // adjustment to ambient static pressure [W].
    Scalar equivalentKineticEnergyFlux = 0.0;

};

/*--- Plane-volume element intersection ---*/

/*!
 * \brief Intersect one convex volume element with a prescribed plane.
 *
 * \param[in] id      Global volume-element ID.
 * \param[in] local   Element node IDs in the local MPI mesh.
 * \param[in] global  Corresponding globally unique mesh node IDs.
 * \param[in] xyz     Corresponding Cartesian nodal coordinates.
 * \param[in] edges   Pairs of indices into the element's node arrays
 *                     (NOT local or global mesh node IDs).
 * \param[in] origin  A point on the integration plane.
 * \param[in] normal  Unit normal defining the positive/downstream side.
 * \return Cut polygon and integration triangles; an empty vertex list
 *         denotes no nonzero-area intersection.
 *
 * Node arrays must have matching sizes and ordering. Intersections are
 * computed along straight element edges; angle sorting and fan
 * triangulation assume that the resulting polygon is convex.
 */
inline Polygon Intersect(

    unsigned long id,

    const std::vector<unsigned long>& local,

    const std::vector<unsigned long>& global,

    const std::vector<Vec>& xyz,

    const std::vector<
        std::array<unsigned short, 2>>& edges,

    const Vec& origin,

    const Vec& normal) {

    Polygon result;

    result.id = id;

    const auto count = xyz.size();

    std::vector<double> d(count);

    bool negative = false;
    bool positive = false;

    /*--- Signed distance: d_i = n . (x_i - origin).
     * Negative and positive values identify opposite sides of the plane.
     * Distances within the absolute tolerance (1e-12 mesh-length units)
     * are treated as zero for intersections passing through mesh nodes.
    ---*/

    for (size_t i = 0; i < count; ++i) {

        d[i] = Dot(Sub(xyz[i], origin), normal);

        if (std::abs(d[i]) < 1.e-12)
            d[i] = 0.0;

        // Record whether any vertex lies strictly on either side.
        negative |= d[i] < 0.0;
        positive |= d[i] > 0.0;
    }

    /*--- Reject uncut elements and handle coincident faces.
     *
     * A genuine cut has nodes on both sides. If the plane coincides with
     * an element face, admit only the element on the negative side.
     * This prevents two neighboring elements from counting that face twice.
     * Cases touching only an edge or point are rejected later by the
     * minimum-vertex and nonzero-area checks.
     ---*/

    if (!negative ||
        (!positive &&
         std::none_of(d.begin(), d.end(),
                     [](double x) { return x == 0.0; })))
        return result;


    /*--- Use global edge/node keys to remove duplicate cut vertices.
     * An element edge is visited only once by the caller, but a node
     * lying on the plane can be encountered through several edges.
     ---*/

    std::map<Key, Vertex> unique;

    // Special case: an original mesh node lies on the plane. Both stored
    // endpoints refer to that node and t = 0 gives its solution exactly.
    auto addNode = [&](unsigned short a) {

        const Key key = {{global[a], global[a]}};

        unique.emplace(
            key,
            Vertex{
                local[a],
                local[a],
                key,
                0.0,
                xyz[a]
            }
        );
    };


    /*--- Intersect each volume-element edge.
     * Its endpoints are indexed in the element-local node arrays.
     * Opposite signed distances mean the edge crosses the plane.
     ---*/

    for (const auto& edge : edges) {

        auto a = edge[0];
        auto b = edge[1];

        if (d[a] == 0.0)
            addNode(a);

        if (d[b] == 0.0)
            addNode(b);

        // Endpoints on the plane were already handled above. An edge
        // wholly on one side produces no additional intersection vertex.
        if (!((d[a] < 0.0 && d[b] > 0.0) ||
              (d[a] > 0.0 && d[b] < 0.0)))
            continue;


        /*--- Canonicalize the edge orientation by global node ID.
         * Neighboring elements and MPI ranks may list the same edge in
         * opposite directions. Sorting gives them identical keys and
         * makes the interpolation fraction refer to the same direction.
         ---*/

        if (global[a] > global[b])
            std::swap(a, b);


        /*--- Linear edge-plane intersection:
         *     x(t) = (1-t) * x_a + t * x_b
         *     d(t) = (1-t) * d_a + t * d_b = 0
         * Hence t = d_a / (d_a - d_b). The opposite signs guarantee
         * a nonzero denominator and an intersection within the edge.
         ---*/

        const double t = d[a] / (d[a] - d[b]);

        // Preserve the endpoint IDs as well as the intersection coordinates;
        // keys will later be used to join adjacent cut polygons.
        const Key key = {{global[a], global[b]}};

        Vec x{};

        for (unsigned short k = 0; k < 3; ++k)

            x[k] = (1.0 - t) * xyz[a][k]
                 + t * xyz[b][k];


        unique.emplace(

            key,

            Vertex{
                local[a],
                local[b],
                key,
                t,
                x
            }
        );
    }


    /*--- A polygon requires at least three vertices ---*/

    if (unique.size() < 3)
        return result;


    /*--- Compute the arithmetic mean of the cut vertices.
     * For a convex polygon this provides an interior reference point for
     * ordering the vertices. It need not be the area-weighted centroid.
     ---*/

    Vec centre{};

    for (const auto& item : unique) {

        result.vertices.push_back(item.second);

        for (unsigned short j = 0; j < 3; ++j)

            centre[j] +=
                item.second.pos[j] / unique.size();
    }


    /*--- Construct a local orthonormal basis (e1, e2) in the plane.
     * Select a Cartesian axis that is not nearly parallel to the normal
     * to avoid a degenerate cross product, then set
     *     e1 = normalize(n x axis),    e2 = n x e1.
     ---*/

    const Vec axis =
        std::abs(normal[0]) < 0.9
        ? Vec{{1, 0, 0}}
        : Vec{{0, 1, 0}};

    const auto e1 = Unit(Cross(normal, axis));

    const auto e2 = Cross(normal, e1);


    /*--- Sort the vertices by their polar angle around the reference point.
     * atan2 resolves the full angular range in the (e1, e2) plane.
     * This turns the unordered edge intersections into a boundary loop.
     ---*/

    auto angle = [&](const Vertex& v) {

        const auto delta = Sub(v.pos, centre);

        return std::atan2(
            Dot(delta, e2),
            Dot(delta, e1)
        );
    };

    std::sort(

        result.vertices.begin(),

        result.vertices.end(),

        [&](const Vertex& a, const Vertex& b) {

            return angle(a) < angle(b);
        }
    );


    /*--- Fan triangulation of the ordered convex polygon.
     * For m vertices, use vertex 0 as a common anchor and create
     * m-2 triangles: (0,1,2), (0,2,3), ..., (0,m-2,m-1).
     * The three-point flow quadrature is performed later in CFlowOutput,
     * not here.
     ---*/

    for (size_t i = 1;
         i + 1 < result.vertices.size();
         ++i) {

        const auto& a = result.vertices[0];
        const auto& b = result.vertices[i];
        const auto& c = result.vertices[i + 1];

        const auto cross = Cross(

            Sub(b.pos, a.pos),

            Sub(c.pos, a.pos)
        );

        // Triangle area A = 0.5 * |(b-a) x (c-a)|. Using the magnitude
        // avoids dependence on the triangle's orientation.
        const double area =
            0.5 * std::sqrt(Dot(cross, cross));

        if (area > 0.0) {

            result.triangles.push_back(

                Triangle{{{a, b, c}}, area}
            );

            result.area += area;
        }
    }


    // A tangency may yield three or more coincident/collinear vertices.
    // Return an empty polygon if no positive-area triangle was constructed.
    if (result.area == 0.0)
        result.vertices.clear();

    return result;
}

/*--- Global cut-polygon connectivity and integration ownership ---*/

/*!
 * \brief Mapping of global cut-element IDs to connected components.
 *
 * The caller gathers the intersection keys from all MPI ranks before
 * invoking Connect. This allows the two nozzle/exterior regions to be
 * distinguished even when a region spans many partitions.
 */
struct Components {

    std::map<unsigned long, size_t> component;

    std::map<unsigned long, int> owner;

    size_t count = 0;
};

/*!
 * \brief Join cut polygons using shared intersection-vertex keys.
 *
 * Each MPI rank describes every local nonempty cut using the same packed
 * record format (all entries are unsigned long integers):
 *
 *   [global_element_ID, number_of_cut_vertices,
 *    key0_node0, key0_node1, key1_node0, key1_node1, ...]
 *
 * \param[in] packed   Concatenated records from every MPI rank.
 * \param[in] counts   Number of packed integer entries sent by each rank.
 * \param[in] offsets  Offset of each rank's block within packed, in entries.
 * \return Connected-component and unique owner maps for all cut elements.
 *
 * A union-find (disjoint-set) structure joins polygons that share a cut
 * vertex. Overlapping/halo copies of a global element share a single ID;
 * its first occurrence in rank order is selected as the integration owner.
 * The caller later uses component areas to select the internal nozzle.
 */
inline Components Connect(

    const std::vector<unsigned long>& packed,

    const std::vector<int>& counts,

    const std::vector<int>& offsets) {

    // Convert sparse global element IDs to dense union-find indices.
    std::map<unsigned long, size_t> index;

    // The first polygon encountered for each globally unique cut vertex.
    std::map<Key, size_t> first;

    // Disjoint-set parent links. parent[i] == i denotes a component root.
    std::vector<size_t> parent;

    Components result;

    /*--- Find the root of the component containing polygon i.
     * Path halving shortens the parent chain as the tree is traversed,
     * reducing the cost of later connectivity queries.
     ---*/

    auto root = [&](size_t i) {

        while (parent[i] != i) {

            parent[i] = parent[parent[i]];

            i = parent[i];
        }

        return i;
    };


    /*--- Process the packed polygon records in ascending rank order.
     * MPI communication is performed by CFlowOutput before this call;
     * every rank reconstructs the same global connectivity from the data.
     ---*/

    for (size_t rank = 0;
         rank < counts.size();
         ++rank) {

        const auto end =
            static_cast<size_t>(offsets[rank])
            + counts[rank];

        for (size_t p = offsets[rank];
             p < end;) {

            // Read the element ID and the number of vertex keys. Each key
            // consumes two subsequent entries in the packed array.
            const auto id = packed[p++];

            const auto n = packed[p++];

            // Reuse the existing disjoint-set index for a halo copy, or
            // allocate a new index for a previously unseen global element.
            auto ins =
                index.emplace(id, parent.size());

            const size_t i = ins.first->second;


            /*--- The first occurrence of the global element owns its cut.
             * Thus only one rank will integrate the polygon even when the
             * original volume element is present as a halo on other ranks.
            ---*/

            if (ins.second) {

                parent.push_back(i);

                result.owner.emplace(
                    id,
                    static_cast<int>(rank)
                );
            }


            /*--- Union polygons sharing any intersection-vertex key.
             * The first map records a representative polygon for each
             * vertex. If another polygon has that key, their sets must
             * represent the same connected cross-sectional region.
            ---*/

            for (unsigned long j = 0; j < n; ++j) {

                const Key key = {{
                    packed[p],
                    packed[p + 1]
                }};

                p += 2;

                auto entry = first.emplace(key, i);

                if (!entry.second) {

                    // Merge the two disjoint sets only if their roots differ.
                    auto a = root(i);

                    auto b = root(entry.first->second);

                    if (a != b)
                        parent[a] = b;
                }
            }
        }
    }


    /*--- Convert disjoint-set roots to consecutive component IDs.
     * The ID itself has no physical meaning (component 0 is not
     * necessarily the nozzle). CFlowOutput computes each component's
     * global area and selects the smaller, isolated nozzle region.
     ---*/

    std::map<size_t, size_t> compact;

    for (const auto& item : index) {

        auto r = root(item.second);

        auto p = compact.emplace(
            r,
            compact.size()
        );

        result.component.emplace(
            item.first,
            p.first->second
        );
    }

    result.count = compact.size();

    return result;
}

} // namespace NetThrustSection