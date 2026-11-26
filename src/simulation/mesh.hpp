#pragma once

#include <igl/fast_winding_number.h>
#include <igl/readOBJ.h>

#include <Eigen/Core>
#include <cmath>
#include <filesystem>

#include "core/exception.hpp"

struct Mesh {
   private:
    Eigen::MatrixXf original_vertices_;

   public:
    static constexpr auto wn_accuracy = 2.0f;
    static constexpr int taylor_order = 2;
    static constexpr float inside_threshold = 0.5;

    std::filesystem::path file_path;

    Eigen::MatrixXf vertices;
    Eigen::MatrixXi faces;

    igl::FastWindingNumberBVH bvh;

    Mesh() = default;

    Mesh(const Mesh&) = delete;
    Mesh& operator=(const Mesh&) = delete;

    Mesh(Mesh&&) = delete;
    Mesh& operator=(Mesh&&) = delete;

    explicit Mesh(const std::filesystem::path& path) : file_path{path} {
        if (!igl::readOBJ(path.string(), vertices, faces)) {
            throw core::Error("Failed to load mesh: " + path.string());
        }

        igl::fast_winding_number(vertices, faces, taylor_order, bvh);
    }

    void fit_to_box(const Eigen::Vector3f& box_min,
                    const Eigen::Vector3f& box_max) {
        if (vertices.rows() == 0) {
            throw core::Error("Cannot rescale an empty mesh");
        }

        // Every fit starts from the source geometry, even on repeated loads.
        if (original_vertices_.rows() == 0) original_vertices_ = vertices;
        const Eigen::Vector3f mesh_min = original_vertices_.colwise().minCoeff();
        const Eigen::Vector3f mesh_max = original_vertices_.colwise().maxCoeff();

        const Eigen::Vector3f mesh_size = mesh_max - mesh_min;
        const Eigen::Vector3f box_size = box_max - box_min;

        if (!mesh_min.allFinite() || !mesh_max.allFinite() ||
            !box_min.allFinite() || !box_max.allFinite() ||
            (mesh_size.array() <= 0.0).any() ||
            (box_size.array() <= 0.0).any()) {
            throw core::Error("Invalid mesh or box dimensions");
        }

        const float scale = (box_size.array() / mesh_size.array()).minCoeff();
        const Eigen::Vector3f fitted_size = scale * mesh_size;
        Eigen::Vector3f fitted_min = box_min + 0.5f * (box_size - fitted_size);
        fitted_min.y() = box_min.y();  // Ground on the floor; no padding below.

        vertices = original_vertices_.rowwise() - mesh_min.transpose();
        vertices *= scale;
        vertices.rowwise() += fitted_min.transpose();

        igl::fast_winding_number(vertices, faces, taylor_order, bvh);
    }

    auto contains(const Eigen::Vector3f& point) const -> bool {
        Eigen::VectorXf winding;
        igl::fast_winding_number(vertices, faces, point, winding);
        return std::abs(winding(0)) > 0.5;
    }

    [[nodiscard]] auto contains_many(const Eigen::MatrixXf& points) const
        -> Eigen::Array<bool, Eigen::Dynamic, 1> {
        Eigen::VectorXf winding;
        igl::fast_winding_number(bvh, wn_accuracy, points, winding);

        return (winding.array().abs() > inside_threshold).eval();
    }
};
