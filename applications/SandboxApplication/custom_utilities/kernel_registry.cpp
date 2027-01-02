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

// System includes
#include <mutex>

#if defined(_WIN32)
#include <windows.h>
#else
#include <dlfcn.h>
#endif

// Project includes
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"
#include "geometries/hexahedra_3d_8.h"
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "geometries/line_3d_2.h"
#include "geometries/line_3d_3.h"
#include "geometries/point_2d.h"
#include "geometries/point_3d.h"
#include "geometries/prism_3d_15.h"
#include "geometries/prism_3d_6.h"
#include "geometries/pyramid_3d_13.h"
#include "geometries/pyramid_3d_5.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_15.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "includes/kratos_components.h"
#include "includes/registry.h"
#include "includes/serializer.h"

// Application includes
#include "custom_conditions/sandbox_condition.h"
#include "custom_elements/sandbox_element.h"
#include "custom_utilities/kernel_abi.h"
#include "custom_utilities/kernel_registry.h"

namespace Kratos {

namespace {

Geometry<Node>::Pointer MakePrototypeGeometry(const std::string& rGeometryName)
{
    using PointsArrayType = Geometry<Node>::PointsArrayType;
    if (rGeometryName == "Triangle2D3") {
        return Kratos::make_shared<Triangle2D3<Node>>(PointsArrayType(3));
    } else if (rGeometryName == "Triangle2D6") {
        return Kratos::make_shared<Triangle2D6<Node>>(PointsArrayType(6));
    } else if (rGeometryName == "Triangle2D10") {
        return Kratos::make_shared<Triangle2D10<Node>>(PointsArrayType(10));
    } else if (rGeometryName == "Triangle2D15") {
        return Kratos::make_shared<Triangle2D15<Node>>(PointsArrayType(15));
    } else if (rGeometryName == "Tetrahedra3D4") {
        return Kratos::make_shared<Tetrahedra3D4<Node>>(PointsArrayType(4));
    } else if (rGeometryName == "Tetrahedra3D10") {
        return Kratos::make_shared<Tetrahedra3D10<Node>>(PointsArrayType(10));
    } else if (rGeometryName == "Quadrilateral2D4") {
        return Kratos::make_shared<Quadrilateral2D4<Node>>(PointsArrayType(4));
    } else if (rGeometryName == "Quadrilateral2D8") {
        return Kratos::make_shared<Quadrilateral2D8<Node>>(PointsArrayType(8));
    } else if (rGeometryName == "Quadrilateral2D9") {
        return Kratos::make_shared<Quadrilateral2D9<Node>>(PointsArrayType(9));
    } else if (rGeometryName == "Hexahedra3D8") {
        return Kratos::make_shared<Hexahedra3D8<Node>>(PointsArrayType(8));
    } else if (rGeometryName == "Hexahedra3D20") {
        return Kratos::make_shared<Hexahedra3D20<Node>>(PointsArrayType(20));
    } else if (rGeometryName == "Hexahedra3D27") {
        return Kratos::make_shared<Hexahedra3D27<Node>>(PointsArrayType(27));
    } else if (rGeometryName == "Point2D") {
        return Kratos::make_shared<Point2D<Node>>(PointsArrayType(1));
    } else if (rGeometryName == "Point3D") {
        return Kratos::make_shared<Point3D<Node>>(PointsArrayType(1));
    } else if (rGeometryName == "Line2D2") {
        return Kratos::make_shared<Line2D2<Node>>(PointsArrayType(2));
    } else if (rGeometryName == "Line2D3") {
        return Kratos::make_shared<Line2D3<Node>>(PointsArrayType(3));
    } else if (rGeometryName == "Line2D4") {
        return Kratos::make_shared<Line2D4<Node>>(PointsArrayType(4));
    } else if (rGeometryName == "Line2D5") {
        return Kratos::make_shared<Line2D5<Node>>(PointsArrayType(5));
    } else if (rGeometryName == "Line3D2") {
        return Kratos::make_shared<Line3D2<Node>>(PointsArrayType(2));
    } else if (rGeometryName == "Line3D3") {
        return Kratos::make_shared<Line3D3<Node>>(PointsArrayType(3));
    } else if (rGeometryName == "Prism3D6") {
        return Kratos::make_shared<Prism3D6<Node>>(PointsArrayType(6));
    } else if (rGeometryName == "Prism3D15") {
        return Kratos::make_shared<Prism3D15<Node>>(PointsArrayType(15));
    } else if (rGeometryName == "Pyramid3D5") {
        return Kratos::make_shared<Pyramid3D5<Node>>(PointsArrayType(5));
    } else if (rGeometryName == "Pyramid3D13") {
        return Kratos::make_shared<Pyramid3D13<Node>>(PointsArrayType(13));
    } else if (rGeometryName == "Triangle3D3") {
        return Kratos::make_shared<Triangle3D3<Node>>(PointsArrayType(3));
    } else if (rGeometryName == "Triangle3D6") {
        return Kratos::make_shared<Triangle3D6<Node>>(PointsArrayType(6));
    } else if (rGeometryName == "Quadrilateral3D4") {
        return Kratos::make_shared<Quadrilateral3D4<Node>>(PointsArrayType(4));
    } else if (rGeometryName == "Quadrilateral3D8") {
        return Kratos::make_shared<Quadrilateral3D8<Node>>(PointsArrayType(8));
    } else if (rGeometryName == "Quadrilateral3D9") {
        return Kratos::make_shared<Quadrilateral3D9<Node>>(PointsArrayType(9));
    }
    KRATOS_ERROR << "Unsupported SandboxApplication geometry name: '" << rGeometryName << "'." << std::endl;
}

} // anonymous namespace

SandboxDynamicLibrary::SandboxDynamicLibrary(const std::string& rPath)
    : mPath(rPath)
{
    KRATOS_TRY
#if defined(_WIN32)
    mpHandle = static_cast<void*>(LoadLibraryA(rPath.c_str()));
    KRATOS_ERROR_IF(mpHandle == nullptr)
        << "Failed to load dynamic kernel library '" << rPath << "'." << std::endl;
#else
    mpHandle = dlopen(rPath.c_str(), RTLD_NOW | RTLD_LOCAL);
    KRATOS_ERROR_IF(mpHandle == nullptr)
        << "Failed to dlopen kernel library '" << rPath << "': " << dlerror() << std::endl;
#endif
    KRATOS_CATCH("")
}

SandboxDynamicLibrary::~SandboxDynamicLibrary()
{
    if (mpHandle != nullptr) {
#if defined(_WIN32)
        FreeLibrary(static_cast<HMODULE>(mpHandle));
#else
        dlclose(mpHandle);
#endif
        mpHandle = nullptr;
    }
}

void* SandboxDynamicLibrary::GetSymbol(const std::string& rSymbolName) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(mpHandle == nullptr)
        << "Dynamic library handle is null for '" << mPath << "'." << std::endl;
#if defined(_WIN32)
    void* p_sym = reinterpret_cast<void*>(GetProcAddress(static_cast<HMODULE>(mpHandle), rSymbolName.c_str()));
    KRATOS_ERROR_IF(p_sym == nullptr)
        << "Symbol '" << rSymbolName << "' not found in '" << mPath << "'." << std::endl;
    return p_sym;
#else
    dlerror(); // Clear any existing error
    void* p_sym = dlsym(mpHandle, rSymbolName.c_str());
    const char* p_err = dlerror();
    KRATOS_ERROR_IF(p_err != nullptr || p_sym == nullptr)
        << "Symbol '" << rSymbolName << "' not found in '" << mPath << "': "
        << (p_err ? p_err : "null symbol") << std::endl;
    return p_sym;
#endif
    KRATOS_CATCH("")
}

SandboxTabulateTensorFloat64 SandboxDynamicLibrary::GetKernelSymbol(const std::string& rSymbolName) const
{
    return reinterpret_cast<SandboxTabulateTensorFloat64>(GetSymbol(rSymbolName));
}

KernelRegistry& KernelRegistry::Instance()
{
    static KernelRegistry instance;
    return instance;
}

int KernelRegistry::Register(std::shared_ptr<SandboxKernelBundle> pBundle)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(pBundle == nullptr) << "Cannot register a null SandboxKernelBundle." << std::endl;

    std::unique_lock<std::shared_mutex> lock(mMutex);

    int assigned_id = -1;
    if (!pBundle->key.empty()) {
        auto it = mIdsByKey.find(pBundle->key);
        if (it != mIdsByKey.end()) {
            assigned_id = it->second;
        }
    }
    if (assigned_id < 0) {
        assigned_id = mNextId++;
    }

    pBundle->id = assigned_id;
    mBundlesById[assigned_id] = pBundle;
    if (!pBundle->key.empty()) {
        mIdsByKey[pBundle->key] = assigned_id;
    }
    return assigned_id;
    KRATOS_CATCH("")
}

std::shared_ptr<const SandboxKernelBundle> KernelRegistry::Get(int KernelId) const
{
    std::shared_lock<std::shared_mutex> lock(mMutex);
    auto it = mBundlesById.find(KernelId);
    KRATOS_ERROR_IF(it == mBundlesById.end())
        << "SandboxKernelBundle with SANDBOX_KERNEL_ID=" << KernelId
        << " is not registered in KernelRegistry." << std::endl;
    return it->second;
}

std::shared_ptr<const SandboxKernelBundle> KernelRegistry::FindByKey(const std::string& rKey) const
{
    std::shared_lock<std::shared_mutex> lock(mMutex);
    auto it_id = mIdsByKey.find(rKey);
    if (it_id == mIdsByKey.end()) {
        return nullptr;
    }
    auto it_bundle = mBundlesById.find(it_id->second);
    return (it_bundle != mBundlesById.end()) ? it_bundle->second : nullptr;
}

int KernelRegistry::FindIdByKey(const std::string& rKey) const
{
    std::shared_lock<std::shared_mutex> lock(mMutex);
    auto it = mIdsByKey.find(rKey);
    return (it != mIdsByKey.end()) ? it->second : -1;
}

bool KernelRegistry::Has(int KernelId) const
{
    std::shared_lock<std::shared_mutex> lock(mMutex);
    return mBundlesById.find(KernelId) != mBundlesById.end();
}

bool KernelRegistry::HasKey(const std::string& rKey) const
{
    std::shared_lock<std::shared_mutex> lock(mMutex);
    return mIdsByKey.find(rKey) != mIdsByKey.end();
}

void KernelRegistry::Unregister(int KernelId)
{
    std::unique_lock<std::shared_mutex> lock(mMutex);
    auto it = mBundlesById.find(KernelId);
    if (it != mBundlesById.end()) {
        if (!it->second->key.empty()) {
            mIdsByKey.erase(it->second->key);
        }
        mBundlesById.erase(it);
    }
}

void KernelRegistry::Clear()
{
    std::unique_lock<std::shared_mutex> lock(mMutex);
    mBundlesById.clear();
    mIdsByKey.clear();
}

void KernelRegistry::RegisterElementAlias(
    const std::string& rElementName,
    const std::string& rGeometryName)
{
    KRATOS_TRY
    std::unique_lock<std::shared_mutex> lock(mMutex);
    if (KratosComponents<Element>::Has(rElementName)) {
        return;
    }
    auto p_geom = MakePrototypeGeometry(rGeometryName);
    auto p_proto = Kratos::make_intrusive<SandboxElement>(0, p_geom);
    mElementAliasPrototypes.push_back(p_proto);
    KratosComponents<Element>::Add(rElementName, *p_proto);
    Serializer::Register(rElementName, *p_proto);
    KRATOS_CATCH("")
}

void KernelRegistry::RegisterConditionAlias(
    const std::string& rConditionName,
    const std::string& rGeometryName)
{
    KRATOS_TRY
    std::unique_lock<std::shared_mutex> lock(mMutex);
    if (KratosComponents<Condition>::Has(rConditionName)) {
        return;
    }
    auto p_geom = MakePrototypeGeometry(rGeometryName);
    auto p_proto = Kratos::make_intrusive<SandboxCondition>(0, p_geom);
    mConditionAliasPrototypes.push_back(p_proto);
    KratosComponents<Condition>::Add(rConditionName, *p_proto);
    Serializer::Register(rConditionName, *p_proto);
    KRATOS_CATCH("")
}

std::vector<std::array<double, 4>> KernelRegistry::GetGeometryIntegrationPoints(
    const std::string& rGeometryName,
    int IntegrationMethodIndex)
{
    KRATOS_TRY
    auto p_geom = MakePrototypeGeometry(rGeometryName);
    const auto method = (IntegrationMethodIndex < 0)
        ? p_geom->GetDefaultIntegrationMethod()
        : static_cast<GeometryData::IntegrationMethod>(IntegrationMethodIndex);
    const auto& r_pts = p_geom->IntegrationPoints(method);
    std::vector<std::array<double, 4>> out;
    out.reserve(r_pts.size());
    for (const auto& r_pt : r_pts) {
        out.push_back({r_pt.X(), r_pt.Y(), r_pt.Z(), r_pt.Weight()});
    }
    return out;
    KRATOS_CATCH("")
}

int KernelRegistry::GetDefaultIntegrationMethod(const std::string& rGeometryName)
{
    KRATOS_TRY
    auto p_geom = MakePrototypeGeometry(rGeometryName);
    return static_cast<int>(p_geom->GetDefaultIntegrationMethod());
    KRATOS_CATCH("")
}

} // namespace Kratos
