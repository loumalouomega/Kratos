//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

#pragma once

// System includes
#include <array>
#include <deque>
#include <memory>
#include <shared_mutex>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/condition.h"
#include "includes/define.h"
#include "includes/element.h"
#include "custom_utilities/kernel_bundle.h"

namespace Kratos {

/**
 * @brief Process-wide, thread-safe registry mapping kernel IDs/keys to SandboxKernelBundle instances.
 *
 * Also manages dynamic element/condition prototype aliases registered in KratosComponents
 * so users can instantiate custom named elements (e.g. "SandboxPoisson") at runtime.
 */
class KRATOS_API(SANDBOX_APPLICATION) KernelRegistry {
public:
    KRATOS_CLASS_POINTER_DEFINITION(KernelRegistry);

    /// Singleton accessor.
    static KernelRegistry& Instance();

    /// Register a kernel bundle and return its assigned positive integer ID.
    /// If bundle->key is non-empty and already registered, replaces the bundle under the same ID.
    int Register(std::shared_ptr<SandboxKernelBundle> pBundle);

    /// Retrieve bundle by ID; throws KRATOS_ERROR if not found.
    std::shared_ptr<const SandboxKernelBundle> Get(int KernelId) const;

    /// Retrieve bundle by key; returns nullptr if not found.
    std::shared_ptr<const SandboxKernelBundle> FindByKey(const std::string& rKey) const;

    /// Retrieve ID by key; returns -1 if not found.
    int FindIdByKey(const std::string& rKey) const;

    /// Check whether a kernel ID is registered.
    bool Has(int KernelId) const;

    /// Check whether a kernel key is registered.
    bool HasKey(const std::string& rKey) const;

    /// Remove a bundle by ID (no-op if absent).
    void Unregister(int KernelId);

    /// Clear all registered bundles (useful in tests).
    void Clear();

    /// Register a named SandboxElement prototype alias for a given geometry name
    /// (e.g. "Triangle2D3", "Tetrahedra3D4", "Quadrilateral2D4", "Hexahedra3D8", ...).
    /// Idempotent if already registered.
    void RegisterElementAlias(
        const std::string& rElementName,
        const std::string& rGeometryName);

    /// Register a named SandboxCondition prototype alias for a given boundary geometry name
    /// (e.g. "Line2D2", "Line2D3", "Triangle3D3", "Triangle3D6", "Quadrilateral3D4", "Quadrilateral3D9").
    /// Idempotent if already registered.
    void RegisterConditionAlias(
        const std::string& rConditionName,
        const std::string& rGeometryName);

    /// Return Kratos's exact reference integration points (xi, eta, zeta, weight) for a geometry
    /// and GeometryData::IntegrationMethod index (-1 = geometry's default integration method).
    static std::vector<std::array<double, 4>> GetGeometryIntegrationPoints(
        const std::string& rGeometryName,
        int IntegrationMethodIndex = -1);

    /// Return Kratos's default GeometryData::IntegrationMethod integer index for a geometry.
    static int GetDefaultIntegrationMethod(const std::string& rGeometryName);

private:
    KernelRegistry() = default;
    ~KernelRegistry() = default;

    KernelRegistry(const KernelRegistry&) = delete;
    KernelRegistry& operator=(const KernelRegistry&) = delete;

    mutable std::shared_mutex mMutex;
    int mNextId = 1;
    std::unordered_map<int, std::shared_ptr<const SandboxKernelBundle>> mBundlesById;
    std::unordered_map<std::string, int> mIdsByKey;
    std::deque<Element::Pointer> mElementAliasPrototypes;
    std::deque<Condition::Pointer> mConditionAliasPrototypes;
};

} // namespace Kratos
