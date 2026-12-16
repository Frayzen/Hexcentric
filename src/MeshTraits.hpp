#pragma once

/// Describes how generic algorithms (e.g. Flooder) see a mesh type.
///
/// A specialization provides:
///   using Id = <element identifier>;
///   static constexpr Id invalid = <id meaning "no element">;
///   static std::size_t elementCount(const Mesh&);
///   static std::size_t index(Id);            // dense index in [0, elementCount)
///   template <typename F>
///   static void forEachNeighbour(const Mesh&, Id, F&& f);  // calls f(Id)
///
/// `index` lets algorithms keep per-element state in plain arrays. For meshes
/// whose ids are already dense integers it is just a cast.
template <typename Mesh>
struct MeshTraits
{
    static_assert(sizeof(Mesh) == 0,
                  "No MeshTraits for this mesh type: specialize MeshTraits<Mesh>.");
};
