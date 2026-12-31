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

    /*--- Signed distance from the integration plane ---*/

    for (size_t i = 0; i < count; ++i) {

        d[i] = Dot(Sub(xyz[i], origin), normal);

        if (std::abs(d[i]) < 1.e-12)
            d[i] = 0.0;

        negative |= d[i] < 0.0;
        positive |= d[i] > 0.0;
    }

    /*--- Reject elements that do not intersect ---*/

    if (!negative ||
        (!positive &&
         std::none_of(d.begin(), d.end(),
                     [](double x) { return x == 0.0; })))
        return result;


    /*--- Store unique intersection vertices ---*/

    std::map<Key, Vertex> unique;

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


    /*--- Intersect each volume-element edge ---*/

    for (const auto& edge : edges) {

        auto a = edge[0];
        auto b = edge[1];

        if (d[a] == 0.0)
            addNode(a);

        if (d[b] == 0.0)
            addNode(b);

        if (!((d[a] < 0.0 && d[b] > 0.0) ||
              (d[a] > 0.0 && d[b] < 0.0)))
            continue;


        /*--- Consistent ordering of global node IDs ---*/

        if (global[a] > global[b])
            std::swap(a, b);


        /*--- Interpolation factor ---*/

        const double t = d[a] / (d[a] - d[b]);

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


    /*--- Calculate polygon centroid ---*/

    Vec centre{};

    for (const auto& item : unique) {

        result.vertices.push_back(item.second);

        for (unsigned short j = 0; j < 3; ++j)

            centre[j] +=
                item.second.pos[j] / unique.size();
    }


    /*--- Construct local in-plane coordinate system ---*/

    const Vec axis =
        std::abs(normal[0]) < 0.9
        ? Vec{{1, 0, 0}}
        : Vec{{0, 1, 0}};

    const auto e1 = Unit(Cross(normal, axis));

    const auto e2 = Cross(normal, e1);


    /*--- Order the polygon vertices circumferentially ---*/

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


    /*--- Triangulate the intersection polygon ---*/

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

        const double area =
            0.5 * std::sqrt(Dot(cross, cross));

        if (area > 0.0) {

            result.triangles.push_back(

                Triangle{{{a, b, c}}, area}
            );

            result.area += area;
        }
    }

    if (result.area == 0.0)
        result.vertices.clear();

    return result;
}

struct Components {

    std::map<unsigned long, size_t> component;

    std::map<unsigned long, int> owner;

    size_t count = 0;
};

inline Components Connect(

    const std::vector<unsigned long>& packed,

    const std::vector<int>& counts,

    const std::vector<int>& offsets) {

    std::map<unsigned long, size_t> index;

    std::map<Key, size_t> first;

    std::vector<size_t> parent;

    Components result;


    /*--- Find the root of each connected component ---*/

    auto root = [&](size_t i) {

        while (parent[i] != i) {

            parent[i] = parent[parent[i]];

            i = parent[i];
        }

        return i;
    };


    /*--- Process polygons from all MPI ranks ---*/

    for (size_t rank = 0;
         rank < counts.size();
         ++rank) {

        const auto end =
            static_cast<size_t>(offsets[rank])
            + counts[rank];

        for (size_t p = offsets[rank];
             p < end;) {

            const auto id = packed[p++];

            const auto n = packed[p++];


            auto ins =
                index.emplace(id, parent.size());

            const size_t i = ins.first->second;


            /*--- Establish unique element ownership ---*/

            if (ins.second) {

                parent.push_back(i);

                result.owner.emplace(
                    id,
                    static_cast<int>(rank)
                );
            }


            /*--- Connect polygons sharing vertices ---*/

            for (unsigned long j = 0; j < n; ++j) {

                const Key key = {{
                    packed[p],
                    packed[p + 1]
                }};

                p += 2;

                auto entry = first.emplace(key, i);

                if (!entry.second) {

                    auto a = root(i);

                    auto b = root(entry.first->second);

                    if (a != b)
                        parent[a] = b;
                }
            }
        }
    }


    /*--- Assign compact connected-component indices ---*/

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