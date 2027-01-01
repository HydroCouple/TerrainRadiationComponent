// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin
//
// Gates for TerrainRadiationComponent, driven through dlopen exactly as a
// host drives it. The geometry is checked on terrain whose answer is known
// in closed form (level ground, a cone, a straight valley), the sun against
// positions computed by another program, and the scaled shortwave against
// the formulas it is defined by. Every terrain and targets file a test
// uses is written under tests/output, where it can be read after the run.

#include <gtest/gtest.h>

#include "hydrocouplesdk/componentabi.h"
#include "hydrocouplesdk/component/abstractmodelcomponent.h"
#include "hydrocouplesdk/core/dimension.h"
#include "hydrocouplesdk/data/exchangeitems1d.h"
#include "hydrocouplesdk/io/meshpackage.h"
#include "hydrocouplesdk/io/netcdfugridwriter.h"
#include "hydrocouplesdk/io/resultreader.h"
#include "hydrocouplesdk/io/ugridreader.h"
#include "hydrocouplespatial.h"
#include "hydrocoupletemporal.h"

#include <nlohmann/json.hpp>

#include <dlfcn.h>

#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace HydroCouple;
using Status = IModelComponent::ComponentStatus;

namespace {

constexpr double kRadian = std::numbers::pi / 180.0;
//! Stefan-Boltzmann constant, W/m2/K4.
constexpr double kStefan = 5.670374419e-8;
//! 0 degC in kelvin.
constexpr double kKelvin = 273.15;

/*!
 * What another component would supply to an input: an output that stands
 * alone, holding the values the test gives it.
 */
struct Feed
{
    explicit Feed(const std::vector<double> &values)
      : output("feed", &dimension, static_cast<int>(values.size()), nullptr,
               nullptr)
    {
        set(values);
    }

    void set(const std::vector<double> &values)
    {
        for (size_t i = 0; i < values.size(); ++i)
            output[static_cast<int>(i)] = values[i];
    }

    SDK::Dimension dimension{"values", "Values"};
    SDK::Output1DDouble output;
};

/*!
 * A terrain that another component would supply: \p cells by \p cells square
 * cells with the south-west corner at the origin, held as whole numbers of
 * two bytes, with \p gap standing for no height.
 */
struct Grid : public SDK::Output1DDouble,
              public virtual HydroCouple::Spatial::IRasterComponentDataItem
{
    static constexpr double gap = -9999.0;

    struct Band : public SDK::Identity,
                  public virtual HydroCouple::Spatial::IRasterBand
    {
        explicit Band(int cells) : SDK::Identity("band"), size(cells) {}
        int64_t xSize() const override { return size; }
        int64_t ySize() const override { return size; }
        HydroCouple::Spatial::IRaster *raster() const override
        {
            return nullptr;
        }
        HydroCouple::Spatial::IRaster::RasterDataType dataType() const override
        {
            return type;
        }
        bool read(int64_t x, int64_t y, int64_t width, int64_t tall,
                  const BufferDescriptor &destination,
                  std::string *) const override
        {
            EXPECT_EQ(destination.kind, DataKind::Int16);
            EXPECT_EQ(destination.shape[0], tall);
            EXPECT_EQ(destination.shape[1], width);
            for (int64_t r = 0; r < tall; ++r)
                for (int64_t c = 0; c < width; ++c)
                    static_cast<int16_t *>(
                        destination.data)[r * width + c] =
                        heights[static_cast<size_t>((y + r) * size + x + c)];
            return true;
        }
        bool write(int64_t, int64_t, int64_t, int64_t,
                   const BufferDescriptor &, std::string *) override
        {
            return false;
        }
        double noData() const override { return gap; }

        int64_t size;
        std::vector<int16_t> heights;
        HydroCouple::Spatial::IRaster::RasterDataType type =
            HydroCouple::Spatial::IRaster::RasterDataType::Int16;
    };

    struct Raster : public SDK::Identity,
                    public virtual HydroCouple::Spatial::IRaster
    {
        explicit Raster(int cells) : SDK::Identity("raster"), band(cells) {}
        int64_t xSize() const override { return band.size; }
        int64_t ySize() const override { return band.size; }
        int64_t rasterBandCount() const override { return 1; }
        void addRasterBand(RasterDataType) override {}
        HydroCouple::Spatial::ISpatialReferenceSystem *
        spatialReferenceSystem() const override
        {
            return reference.get();
        }
        void geoTransformation(double *transform) const override
        {
            const double six[6] = {west, 1.0, turn, south + double(band.size),
                                   0.0, -1.0};
            std::copy(six, six + 6, transform);
        }
        HydroCouple::Spatial::IRasterBand *
        getRasterBand(int64_t index) const override
        {
            return index == 0 ? const_cast<Band *>(&band) : nullptr;
        }

        Band band;
        double turn = 0.0; //!< Not 0: the raster is not north-up.
        double west = 0.0;  //!< Easting of its west edge.
        double south = 0.0; //!< Northing of its south edge.
        std::unique_ptr<HydroCouple::Spatial::ISpatialReferenceSystem>
            reference; //!< Its map projection; null: none.
    };

    Grid(int cells, const std::function<double(double, double)> &height)
      : SDK::Output1DDouble("grid", &dimension, 1, nullptr, nullptr),
        held(cells)
    {
        for (int row = 0; row < cells; ++row)
            for (int column = 0; column < cells; ++column)
                held.band.heights.push_back(static_cast<int16_t>(
                    std::lround(height(column + 0.5, cells - row - 0.5))));
    }

    HydroCouple::Spatial::IRaster *raster() const override
    {
        return const_cast<Raster *>(&held);
    }
    IDimension *xDimension() const override { return nullptr; }
    IDimension *yDimension() const override { return nullptr; }
    IDimension *bandDimension() const override { return nullptr; }

    SDK::Dimension dimension{"cells", "Cells"};
    Raster held;
};

//! Keeps the message of a component's last status change.
struct Told
    : public ISlot<const std::shared_ptr<IComponentStatusChangeEventArgs> &>
{
    void operator()(
        const ISignal<const std::shared_ptr<IComponentStatusChangeEventArgs>
                          &> &,
        const std::shared_ptr<IComponentStatusChangeEventArgs> &change) override
    {
        message = change->message();
    }
    std::string message;
};

//! One row of the component's rock_faces.csv.
struct RockFace
{
    int aspect = 0;     //!< Degrees from north the face looks to.
    int slope = 0;      //!< Lower bound of its steepness band, degrees.
    double share = 0.0; //!< Of the target's view.
    double sky = 0.0;   //!< Its own sky view factor.
    double albedo = 0.0; //!< Share of the shortwave it reflects.
};

//! NAD83 / UTM zone 12N as GDAL writes it (EPSG:26912).
const char *const kUtm12 =
    "PROJCS[\"NAD83 / UTM zone 12N\",GEOGCS[\"NAD83\","
    "DATUM[\"North_American_Datum_1983\","
    "SPHEROID[\"GRS 1980\",6378137,298.257222101]],"
    "PRIMEM[\"Greenwich\",0],UNIT[\"degree\",0.0174532925199433]],"
    "PROJECTION[\"Transverse_Mercator\"],"
    "PARAMETER[\"latitude_of_origin\",0],"
    "PARAMETER[\"central_meridian\",-111],"
    "PARAMETER[\"scale_factor\",0.9996],"
    "PARAMETER[\"false_easting\",500000],"
    "PARAMETER[\"false_northing\",0],UNIT[\"metre\",1]]";

/*!
 * The plugin, loaded once for the suite, and the helpers that write a
 * terrain, write targets, run an instance and read what it gives.
 */
class TerrainRadiationTest : public ::testing::Test
{
  protected:
    static void SetUpTestSuite()
    {
        s_handle = dlopen(TERRAINRADIATION_PLUGIN, RTLD_NOW | RTLD_LOCAL);
        ASSERT_NE(s_handle, nullptr) << dlerror();
        auto info = reinterpret_cast<HydroCoupleComponentInfoFn>(
            dlsym(s_handle, HYDROCOUPLE_COMPONENT_INFO_SYMBOL));
        ASSERT_NE(info, nullptr) << dlerror();
        s_info = dynamic_cast<IModelComponentInfo *>(info());
        ASSERT_NE(s_info, nullptr);
        s_folder = std::filesystem::path(TERRAINRADIATION_OUTPUT_DIR);
        std::filesystem::create_directories(s_folder);
    }

    static void TearDownTestSuite()
    {
        s_info = nullptr;
        if (s_handle)
            dlclose(s_handle);
        s_handle = nullptr;
    }

    /*!
     * Writes an Arc/Info ASCII grid of \p cells by \p cells square cells
     * with its south-west corner at (\p west, \p south), heights from
     * \p height at the cell centers, and returns its path. \p wkt, when
     * given, goes into the .prj file beside it.
     */
    static std::string writeTerrain(
        const std::string &name, int cells, double cellSize,
        const std::function<double(double, double)> &height,
        double west = 0.0, double south = 0.0, const char *wkt = nullptr)
    {
        const std::filesystem::path path = s_folder / (name + ".asc");
        std::ofstream file(path);
        file.precision(10);
        file << "ncols " << cells << "\nnrows " << cells << "\nxllcorner "
             << west << "\nyllcorner " << south << "\ncellsize " << cellSize
             << "\nNODATA_value -9999\n";
        for (int row = 0; row < cells; ++row)
        {
            const double y = south + (cells - row - 0.5) * cellSize;
            for (int column = 0; column < cells; ++column)
                file << height(west + (column + 0.5) * cellSize, y) << ' ';
            file << '\n';
        }
        std::filesystem::remove(s_folder / (name + ".prj"));
        if (wkt)
            std::ofstream(s_folder / (name + ".prj")) << wkt;
        return path.string();
    }

    //! Writes \p text as the targets file \p name and returns its path.
    static std::string writeTargets(const std::string &name,
                                    const std::string &text)
    {
        const std::filesystem::path path = s_folder / (name + ".csv");
        std::ofstream(path) << text;
        return path.string();
    }

    //! A fresh instance with its arguments created.
    static std::unique_ptr<IModelComponent> create()
    {
        std::unique_ptr<IModelComponent> component =
            s_info->createComponentInstance();
        component->initialize();
        EXPECT_EQ(component->status(), Status::Initialized);
        return component;
    }

    //! Sets one argument from JSON text, as a host does.
    static void set(IModelComponent &component, const std::string &id,
                    const nlohmann::json &payload)
    {
        for (IArgument *argument : component.arguments())
        {
            if (argument->id() != id)
                continue;
            std::string message;
            EXPECT_TRUE(argument->initialize(
                payload.dump(), IArgument::ArgumentInputType::JSON, message))
                << id << ": " << message;
            return;
        }
        ADD_FAILURE() << "no argument \"" << id << "\"";
    }

    /*!
     * An instance over \p terrain and \p targets at \p latitude,
     * \p longitude on Arizona's clock, one minute steps from \p start,
     * initialized again so that the arguments are latched. The diffuse
     * light is split off by Erbs et al. and comes evenly from the whole
     * sky, the simplest rules to work out by hand; they are not the
     * defaults. \p more sets further arguments first.
     */
    static std::unique_ptr<IModelComponent> configured(
        const std::string &terrain, const std::string &targets,
        const std::string &start, const std::string &end,
        const std::map<std::string, nlohmann::json> &more = {},
        double latitude = 36.1, double longitude = -112.1)
    {
        std::unique_ptr<IModelComponent> component = create();
        set(*component, "terrain", {{"values", {terrain}}});
        set(*component, "targets", {{"values", {targets}}});
        set(*component, "start_time", {{"values", {start}}});
        set(*component, "end_time", {{"values", {end}}});
        set(*component, "time_step", {{"values", {60.0}}});
        set(*component, "time_substep", {{"values", {60.0}}});
        set(*component, "utc_offset", {{"values", {-7.0}}});
        set(*component, "diffuse_model", {{"values", {"erbs"}}});
        set(*component, "diffuse_sky", {{"values", {"even"}}});
        if (!std::isnan(latitude))
        {
            set(*component, "latitude", {{"values", {latitude}}});
            set(*component, "longitude", {{"values", {longitude}}});
        }
        for (const auto &[id, payload] : more)
            set(*component, id, payload);
        component->initialize();
        return component;
    }

    //! The values of the output \p id, one per target.
    static std::vector<double> values(const IModelComponent &component,
                                      const std::string &id)
    {
        for (IOutput *output : component.outputs())
        {
            if (output->id() != id)
                continue;
            const int64_t length = output->shape().at(0);
            std::vector<double> result(static_cast<size_t>(length));
            BufferDescriptor destination;
            destination.data = result.data();
            destination.kind = DataKind::Float64;
            destination.rank = 1;
            destination.shape = &length;
            const int64_t start = 0;
            std::string message;
            EXPECT_TRUE(output->getValuesInto(
                destination, std::span<const int64_t>(&start, 1),
                std::span<const int64_t>(&length, 1), &message))
                << message;
            return result;
        }
        ADD_FAILURE() << "no output \"" << id << "\"";
        return {};
    }

    //! The first value of the output \p id.
    static double value(const IModelComponent &component,
                        const std::string &id)
    {
        const std::vector<double> all = values(component, id);
        return all.empty() ? std::nan("") : all.front();
    }

    //! The lines of a file the component wrote.
    static std::vector<std::string> lines(const std::filesystem::path &path)
    {
        std::vector<std::string> result;
        std::ifstream file(path);
        std::string line;
        while (std::getline(file, line))
            result.push_back(line);
        return result;
    }

    //! Writes \p mesh as the UGRID file \p name and returns its path.
    static std::string writeMesh(const std::string &name,
                                 const SDK::IO::MeshDefinition &mesh)
    {
        const std::filesystem::path path = s_folder / (name + ".nc");
        SDK::IO::NetCDFUGRIDWriter writer(path, mesh);
        EXPECT_EQ(writer.initialize(), 0) << writer.errorMessage();
        writer.finalize();
        return path.string();
    }

    /*!
     * As configured(), with the mesh file \p mesh in place of a targets
     * file.
     */
    static std::unique_ptr<IModelComponent> onMesh(
        const std::string &terrain, const std::string &mesh,
        const std::string &start, const std::string &end,
        std::map<std::string, nlohmann::json> more = {})
    {
        more["mesh"] = {{"@uri", mesh}};
        return configured(terrain, "", start, end, more);
    }

    //! The output \p id.
    static IOutput *outputOf(const IModelComponent &component,
                             const std::string &id)
    {
        for (IOutput *output : component.outputs())
            if (output->id() == id)
                return output;
        ADD_FAILURE() << "no output \"" << id << "\"";
        return nullptr;
    }

    //! All values of the variable \p id in the NetCDF file \p path, time
    //! after time, \p count each; \p times receives the times.
    static std::string contents(const std::string &path)
    {
        std::ifstream file(path, std::ios::binary);
        return {std::istreambuf_iterator<char>(file), {}};
    }

    static std::vector<double> recorded(const std::string &path,
                                        const std::string &id, int64_t count,
                                        std::vector<double> &times)
    {
        std::string message;
        auto reader = SDK::IO::createResultReader("netcdf_ugrid", message);
        EXPECT_TRUE(reader && reader->open(path, message)) << message;
        if (!reader)
            return {};
        SDK::IO::ResultEntry entry;
        entry.itemId = id;
        entry.variable = id;
        entry.kind = DataKind::Float64;
        EXPECT_TRUE(reader->readTimes(entry, times, message)) << message;
        entry.shape = {static_cast<int64_t>(times.size()), count};
        std::vector<double> all(times.size() * static_cast<size_t>(count));
        BufferDescriptor destination;
        destination.data = all.data();
        destination.kind = DataKind::Float64;
        destination.rank = 2;
        destination.shape = entry.shape.data();
        const std::vector<int64_t> start = {0, 0};
        EXPECT_TRUE(
            reader->read(entry, start, entry.shape, destination, message))
            << id << ": " << message;
        return all;
    }

    /*!
     * Three faces over the valley of valley(): a triangle on its east side,
     * a square on its floor, and a long face across the west side. The
     * nodes stand above the terrain, where they must not lift the eye: they
     * are a bed that another survey measured.
     */
    static SDK::IO::MeshDefinition threeFaces()
    {
        SDK::IO::MeshDefinition mesh;
        mesh.meshName = "lake";
        mesh.nodeX = {230.0, 242.0, 230.0, 196.0, 204.0, 204.0,
                      196.0, 120.0, 180.0, 180.0, 120.0};
        mesh.nodeY = {200.0, 200.0, 212.0, 196.0, 196.0, 204.0,
                      204.0, 180.0, 180.0, 220.0, 220.0};
        mesh.nodeZ.assign(11, 60.0);
        mesh.faceNodeOffsets = {0, 3, 7, 11};
        mesh.faceNodes = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
        return mesh;
    }

    //! Two pipes, the first with a bend; the second is called "C 2".
    static SDK::IO::MeshDefinition twoPipes()
    {
        SDK::IO::MeshDefinition mesh;
        mesh.meshName = "pipes";
        mesh.nodeX = {200.0, 240.0, 300.0};
        mesh.nodeY = {100.0, 200.0, 200.0};
        mesh.edgeNodes = {{0, 1}, {2, 1}};
        mesh.edgeIds = {"C1", "C 2"};
        mesh.edgeLineOffsets = {0, 3, 5};
        mesh.edgeLineX = {200.0, 200.0, 240.0, 300.0, 240.0};
        mesh.edgeLineY = {100.0, 200.0, 200.0, 200.0, 200.0};
        return mesh;
    }

    //! Connects \p feed to the input \p id.
    static void connect(IModelComponent &component, const std::string &id,
                        Feed &feed)
    {
        for (IInput *input : component.inputs())
        {
            if (input->id() != id)
                continue;
            ASSERT_TRUE(input->setProvider(&feed.output));
            feed.output.addConsumer(input);
            return;
        }
        ADD_FAILURE() << "no input \"" << id << "\"";
    }

    //! The rows of the rock_faces.csv in \p folder; only those of the
    //! target \p only, when it is given.
    static std::vector<RockFace> rockFaces(const std::filesystem::path &folder,
                                           const std::string &only = {})
    {
        std::vector<RockFace> faces;
        const std::vector<std::string> rows = lines(folder / "rock_faces.csv");
        for (size_t r = 1; r < rows.size(); ++r)
        {
            std::istringstream row(rows[r]);
            std::string id, aspect, slope, share, sky, albedo;
            std::getline(row, id, ',');
            std::getline(row, aspect, ',');
            std::getline(row, slope, ',');
            std::getline(row, share, ',');
            std::getline(row, sky, ',');
            std::getline(row, albedo, ',');
            if (only.empty() || id == only)
                faces.push_back({std::stoi(aspect), std::stoi(slope),
                                 std::stod(share), std::stod(sky),
                                 std::stod(albedo)});
        }
        return faces;
    }

    /*!
     * The temperatures, K, at which rock faces without heat storage neither
     * gain nor lose heat: each takes up \p sun W/m2 of shortwave, the
     * sky's longwave \p dome through its sky view and the other faces'
     * black-body longwave through the rest, radiates with \p emissivity,
     * and passes \p exchange W/m2/K to air at \p air K.
     */
    static std::vector<double> balanced(const std::vector<RockFace> &faces,
                                        const std::vector<double> &sun,
                                        double dome, double air,
                                        double exchange, double emissivity)
    {
        std::vector<double> rock(faces.size(), air);
        for (int round = 0; round < 300; ++round)
        {
            const double glow = glowOf(faces, rock);
            for (size_t f = 0; f < faces.size(); ++f)
            {
                double low = air - 150.0, high = air + 250.0;
                for (int i = 0; i < 80; ++i)
                {
                    const double t = 0.5 * (low + high);
                    const double gain =
                        sun[f] +
                        emissivity * (faces[f].sky * dome +
                                      (1.0 - faces[f].sky) * glow) -
                        emissivity * kStefan * std::pow(t, 4) +
                        exchange * (air - t);
                    (gain > 0.0 ? low : high) = t;
                }
                rock[f] = 0.5 * (low + high);
            }
        }
        return rock;
    }

    //! The black-body longwave of \p faces at \p rock K, averaged by share.
    static double glowOf(const std::vector<RockFace> &faces,
                         const std::vector<double> &rock)
    {
        double glow = 0.0, share = 0.0;
        for (size_t f = 0; f < faces.size(); ++f)
        {
            glow += faces[f].share * kStefan * std::pow(rock[f], 4);
            share += faces[f].share;
        }
        return glow / share;
    }

    /*!
     * The light that goes back and forth between rock faces, counted bounce
     * after bounce: each face receives \p sun W/m2 from the sun and the sky,
     * reflects its albedo's share, and the mean of what all send, by their
     * shares of the view, falls on each through the part of its view that is
     * not sky. Returns what each face receives in the end.
     */
    static std::vector<double> bounced(const std::vector<RockFace> &faces,
                                       const std::vector<double> &sun)
    {
        std::vector<double> received = sun, next = sun;
        for (int bounce = 0; bounce < 200; ++bounce)
        {
            double sent = 0.0, share = 0.0;
            for (size_t f = 0; f < faces.size(); ++f)
            {
                sent += faces[f].share * faces[f].albedo * next[f];
                share += faces[f].share;
            }
            for (size_t f = 0; f < faces.size(); ++f)
            {
                next[f] = (1.0 - faces[f].sky) * sent / share;
                received[f] += next[f];
            }
        }
        return received;
    }

    //! What \p faces that receive \p light W/m2 reflect to the target.
    static double reflectedBy(const std::vector<RockFace> &faces,
                              const std::vector<double> &light)
    {
        double sum = 0.0;
        for (size_t f = 0; f < faces.size(); ++f)
            sum += faces[f].share * faces[f].albedo * light[f];
        return sum;
    }

    //! The cosine at which the sun of \p component meets a slope that looks
    //! to \p aspect and is \p slope steep, degrees; not below 0.
    static double cosineOn(const IModelComponent &component, double aspect,
                           double slope)
    {
        const double elevation =
            value(component, "solar_elevation") * kRadian;
        const double azimuth = value(component, "solar_azimuth") * kRadian;
        return std::max(
            0.0, std::sin(slope * kRadian) * std::cos(elevation) *
                         std::cos(azimuth - aspect * kRadian) +
                     std::cos(slope * kRadian) * std::sin(elevation));
    }

    /*!
     * A plane through (200, 200, 100) that rises to the north at
     * \p degrees: a slope that looks south. 400 m across.
     */
    static std::string southSlope(const std::string &name, double degrees)
    {
        return writeTerrain(name, 400, 1.0, [=](double, double y) {
            return 100.0 + (y - 200.0) * std::tan(degrees * kRadian);
        });
    }

    //! Level ground at height 100, 400 m across.
    static std::string level()
    {
        return writeTerrain("level", 400, 1.0,
                            [](double, double) { return 100.0; });
    }

    /*!
     * A straight valley running north-south through x = 200: the ground
     * rises from the valley line at \p east degrees to the east and
     * \p west degrees to the west. 400 m across.
     */
    static std::string valley(const std::string &name, double east,
                              double west)
    {
        return writeTerrain(name, 400, 1.0, [=](double x, double) {
            return x > 200.0 ? (x - 200.0) * std::tan(east * kRadian)
                             : (200.0 - x) * std::tan(west * kRadian);
        });
    }

    static void *s_handle;
    static IModelComponentInfo *s_info;
    static std::filesystem::path s_folder;
};

void *TerrainRadiationTest::s_handle = nullptr;
IModelComponentInfo *TerrainRadiationTest::s_info = nullptr;
std::filesystem::path TerrainRadiationTest::s_folder;

const char *const kCenter = "id,x,y\nA,200,200\n";

} // namespace

// ── The sun ───────────────────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, TheSunStandsWhereAnotherProgramPutsIt)
{
    // Elevation without refraction and azimuth from pvlib 0.13.0's
    // spa_python (the NREL solar position algorithm). The last row is the
    // worked example of Reda and Andreas (2004): 39.872046 and 194.34024.
    struct Case
    {
        const char *when;
        double offset, latitude, longitude, elevation, azimuth;
    };
    const Case cases[] = {
        {"2001-09-22 12:00", -7, 36.1, -112.1, 53.6364, 171.1286},
        {"2001-09-22 07:30", -7, 36.1, -112.1, 13.9352, 100.2458},
        {"2001-06-21 16:45", -7, 36.86, -111.59, 33.9277, 275.4379},
        {"2001-12-21 09:10", -7, 35.77, -113.36, 13.9909, 133.2181},
        {"2015-03-20 18:00", 1, 52.0, 5.0, 7.1989, 260.5358},
        {"2003-10-17 12:30:30", -7, 39.742476, -105.1786, 39.8721, 194.3403},
    };
    const std::string terrain = level();
    const std::string targets = writeTargets("center", kCenter);
    for (const Case &c : cases)
    {
        auto component = configured(
            terrain, targets, c.when, c.when,
            {{"utc_offset", {{"values", {c.offset}}}}}, c.latitude,
            c.longitude);
        ASSERT_TRUE(component->validate().empty());
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        EXPECT_NEAR(value(*component, "solar_elevation"), c.elevation, 0.02)
            << c.when;
        EXPECT_NEAR(value(*component, "solar_azimuth"), c.azimuth, 0.02)
            << c.when;
    }
}

TEST_F(TerrainRadiationTest, AClockOffByAnHourMovesTheSun)
{
    const std::string terrain = level();
    const std::string targets = writeTargets("center", kCenter);
    auto component =
        configured(terrain, targets, "2001-09-22 07:30", "2001-09-22 07:30",
                   {{"utc_offset", {{"values", {-6.0}}}}});
    component->prepare();
    // 07:30 on a clock six hours behind universal time is 06:30 in
    // Arizona: pvlib gives 1.8939 degrees there, not the 13.9352 of 07:30.
    EXPECT_NEAR(value(*component, "solar_elevation"), 1.8939, 0.02);
}

TEST_F(TerrainRadiationTest, WithoutAUtcOffsetTheTargetsAreRefused)
{
    auto component = create();
    set(*component, "terrain", {{"values", {level()}}});
    set(*component, "targets",
        {{"values", {writeTargets("center", kCenter)}}});
    component->initialize();
    EXPECT_EQ(component->status(), Status::Failed);
}

// ── Horizons and the sky view factor ──────────────────────────────────────

TEST_F(TerrainRadiationTest, LevelGroundSeesTheWholeSkyAndIsNeverShadedByDay)
{
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 12:00", "2001-09-22 12:02");
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_DOUBLE_EQ(value(*component, "sky_view_factor"), 1.0);
    EXPECT_DOUBLE_EQ(value(*component, "diffuse_factor"), 1.0);
    EXPECT_DOUBLE_EQ(value(*component, "shade_factor"), 0.0);
    EXPECT_DOUBLE_EQ(value(*component, "direct_factor"), 1.0);
}

TEST_F(TerrainRadiationTest, AtNightTheShadeFactorIsOne)
{
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 23:00", "2001-09-22 23:00");
    component->prepare();
    EXPECT_LT(value(*component, "solar_elevation"), -10.0);
    EXPECT_DOUBLE_EQ(value(*component, "shade_factor"), 1.0);
    EXPECT_DOUBLE_EQ(value(*component, "direct_factor"), 0.0);
    // Only diffuse light is left to scale, and all the sky is open.
    EXPECT_DOUBLE_EQ(value(*component, "shortwave_factor"), 1.0);
}

TEST_F(TerrainRadiationTest, InsideAConeTheSkyViewIsTheSquaredCosine)
{
    // The ground rises at 30 degrees in every direction from the target,
    // so the horizon stands at 30 degrees all round: cos^2 30 = 0.75.
    const std::string terrain =
        writeTerrain("cone", 400, 1.0, [](double x, double y) {
            return std::hypot(x - 200.0, y - 200.0) * std::tan(30.0 * kRadian);
        });
    auto component =
        configured(terrain, writeTargets("center", kCenter),
                   "2001-09-22 12:00", "2001-09-22 12:00",
                   {{"search_distance", {{"values", {150.0}}}},
                    {"output_folder",
                     {{"values", {(s_folder / "cone_out").string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    // The eye stands 0.4 m up, on the rounded tip of the gridded cone.
    EXPECT_NEAR(value(*component, "sky_view_factor"), 0.75, 0.004);

    const std::vector<std::string> table =
        lines(s_folder / "cone_out" / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    EXPECT_EQ(table[0], "id,sample_points,latitude,longitude,"
                        "grid_convergence_degree,sky_view_factor,"
                        "mean_horizon_degree");
    std::stringstream row(table[1]);
    std::string field;
    std::vector<std::string> fields;
    while (std::getline(row, field, ','))
        fields.push_back(field);
    ASSERT_EQ(fields.size(), 7u);
    EXPECT_EQ(fields[0], "A");
    EXPECT_EQ(fields[1], "1");
    EXPECT_NEAR(std::stod(fields[6]), 30.0, 0.2);
}

TEST_F(TerrainRadiationTest, InAStraightValleyTheSkyViewIsTheMeanCosine)
{
    // Walls at 40 and 20 degrees: (cos 40 + cos 20) / 2 = 0.85287.
    auto component =
        configured(valley("valley_40_20", 40.0, 20.0),
                   writeTargets("center", kCenter), "2001-09-22 12:00",
                   "2001-09-22 12:00",
                   {{"search_distance", {{"values", {150.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "sky_view_factor"),
                (std::cos(40.0 * kRadian) + std::cos(20.0 * kRadian)) / 2.0,
                0.002);
}

TEST_F(TerrainRadiationTest, FewerScanDirectionsStillAverageOverTheFan)
{
    // Eight directions over the valley: north and south see no wall, east
    // sees 40 degrees, west 20, and the four diagonals sin 45 of each
    // wall's tangent.
    auto component =
        configured(valley("valley_40_20", 40.0, 20.0),
                   writeTargets("center", kCenter), "2001-09-22 12:00",
                   "2001-09-22 12:00",
                   {{"search_distance", {{"values", {150.0}}}},
                    {"azimuth_count", {{"values", {8}}}}});
    component->prepare();
    const double east = std::tan(40.0 * kRadian), west = std::tan(20.0 * kRadian);
    const double half = std::sin(45.0 * kRadian);
    const double expected =
        (2.0 + 1.0 / (1.0 + east * east) + 1.0 / (1.0 + west * west) +
         2.0 / (1.0 + east * east * half * half) +
         2.0 / (1.0 + west * west * half * half)) /
        8.0;
    EXPECT_NEAR(value(*component, "sky_view_factor"), expected, 0.002);
}

TEST_F(TerrainRadiationTest, FarGroundDropsBelowALevelLineWithTheEarthsCurve)
{
    // Level ground with a step of 3 m up at 5 km. On a flat earth the step
    // would stand 0.034 degrees above the horizon in every direction; the
    // earth's surface falls 2 m in 5.05 km, which leaves 0.011 degrees.
    const std::string terrain =
        writeTerrain("far_step", 240, 50.0, [](double x, double y) {
            return std::hypot(x - 6000.0, y - 6000.0) >= 5000.0 ? 3.0 : 0.0;
        });
    auto component = configured(
        terrain, writeTargets("far_center", "id,x,y,z\nA,6000,6000,0\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {5600.0}}}},
         {"output_folder", {{"values", {(s_folder / "far_out").string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> table =
        lines(s_folder / "far_out" / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    const double horizon =
        std::stod(table[1].substr(table[1].rfind(',') + 1));
    EXPECT_GT(horizon, 0.004);
    EXPECT_LT(horizon, 0.02);

    // A scan that stops at 4 km never reaches the step.
    auto near = configured(
        terrain, writeTargets("far_center", "id,x,y,z\nA,6000,6000,0\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {4000.0}}}}});
    near->prepare();
    ASSERT_EQ(near->status(), Status::Updated);
    EXPECT_DOUBLE_EQ(value(*near, "sky_view_factor"), 1.0);
}

TEST_F(TerrainRadiationTest, TheTerrainIsReadAtItsCellCenters)
{
    // Level ground with a cliff of 20 m to the south and to the east: the
    // cells whose centers lie 20.5 m away or beyond are high. From the cell
    // corner (200, 200) the scan meets half the cliff's height 20 m away
    // and all of it 21 m away, where it stands atan(20 / 21) = 43.60
    // degrees high. With four scan directions the mean horizon is a
    // quarter of twice that. Heights taken half a cell off would give 45
    // degrees for a cliff.
    const std::string terrain =
        writeTerrain("cliffs", 400, 1.0, [](double x, double y) {
            return x > 220.0 || y < 180.0 ? 20.0 : 0.0;
        });
    auto component = configured(
        terrain, writeTargets("corner", "id,x,y\nA,200,200\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {100.0}}}},
         {"azimuth_count", {{"values", {4}}}},
         {"output_folder",
          {{"values", {(s_folder / "cliffs_out").string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> table =
        lines(s_folder / "cliffs_out" / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    EXPECT_NEAR(std::stod(table[1].substr(table[1].rfind(',') + 1)),
                std::atan(20.0 / 21.0) / kRadian / 2.0, 0.02);
    const double clear = 1.0 / (1.0 + (20.0 / 21.0) * (20.0 / 21.0));
    EXPECT_NEAR(value(*component, "sky_view_factor"), (2.0 + 2.0 * clear) / 4.0,
                1e-4);
}

TEST_F(TerrainRadiationTest, TheEyeIsNeverBelowTheTerrain)
{
    // A water level 50 m under level ground would look at a wall all
    // round; the eye is put on the ground instead. One 50 m above the
    // ground sees all the sky as well.
    for (const char *targets :
         {"id,x,y,z\nA,200,200,50\n", "id,x,y,z\nA,200,200,150\n"})
    {
        auto component =
            configured(level(), writeTargets("level_z", targets),
                       "2001-09-22 12:00", "2001-09-22 12:00");
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        EXPECT_DOUBLE_EQ(value(*component, "sky_view_factor"), 1.0);
    }
}

TEST_F(TerrainRadiationTest, AWaterLevelAboveTheValleyFloorLowersTheWalls)
{
    // From 20 m above the valley line the 40 degree wall starts 23.8 m
    // away: the horizon to the east is lower than from the floor, where
    // the sky view is 0.853.
    auto component = configured(
        valley("valley_40_20", 40.0, 20.0),
        writeTargets("raised", "id,x,y,z\nA,200,200,20\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}}});
    component->prepare();
    const double sky = value(*component, "sky_view_factor");
    EXPECT_GT(sky, 0.87);
    EXPECT_LT(sky, 0.99);
}

// ── Shade ─────────────────────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, TheEastWallShadesTheMorningSunOnlyWhenItIsHigher)
{
    // At 07:30 on 22 September 2001 the sun stands 13.94 degrees high at
    // azimuth 100.25. Looking that way, an east wall of 15 degrees reaches
    // 14.77 degrees and one of 13 degrees 12.80.
    const std::string targets = writeTargets("center", kCenter);
    auto shaded = configured(valley("valley_15", 15.0, 5.0), targets,
                             "2001-09-22 07:30", "2001-09-22 07:30",
                             {{"search_distance", {{"values", {150.0}}}}});
    shaded->prepare();
    EXPECT_DOUBLE_EQ(value(*shaded, "shade_factor"), 1.0);
    EXPECT_DOUBLE_EQ(value(*shaded, "direct_factor"), 0.0);

    auto lit = configured(valley("valley_13", 13.0, 5.0), targets,
                          "2001-09-22 07:30", "2001-09-22 07:30",
                          {{"search_distance", {{"values", {150.0}}}}});
    lit->prepare();
    EXPECT_DOUBLE_EQ(value(*lit, "shade_factor"), 0.0);
    EXPECT_DOUBLE_EQ(value(*lit, "direct_factor"), 1.0);
}

TEST_F(TerrainRadiationTest, TheWestWallDoesNotShadeTheMorningSun)
{
    // The same morning with the high wall on the other side.
    auto component =
        configured(valley("valley_west_15", 5.0, 15.0),
                   writeTargets("center", kCenter), "2001-09-22 07:30",
                   "2001-09-22 07:30",
                   {{"search_distance", {{"values", {150.0}}}}});
    component->prepare();
    EXPECT_DOUBLE_EQ(value(*component, "shade_factor"), 0.0);
}

TEST_F(TerrainRadiationTest, AStepThatStraddlesTheShadowIsPartlyShaded)
{
    // The sun clears the 15 degree east wall when it is 14.77 degrees
    // high, a few minutes after 07:34. A 20 minute step centered on 07:35,
    // tried every minute, is shaded for part of its sun.
    auto component =
        configured(valley("valley_15", 15.0, 5.0),
                   writeTargets("center", kCenter), "2001-09-22 07:35",
                   "2001-09-22 07:35",
                   {{"search_distance", {{"values", {150.0}}}},
                    {"time_step", {{"values", {1200.0}}}}});
    component->prepare();
    const double shade = value(*component, "shade_factor");
    EXPECT_GT(shade, 0.3);
    EXPECT_LT(shade, 0.7);
    EXPECT_DOUBLE_EQ(value(*component, "direct_factor"), 1.0 - shade);
}

TEST_F(TerrainRadiationTest, ATargetIsShadedByTheShareOfItsPointsInShadow)
{
    // A line across the valley from x = 172 to 222, sampled in the middle
    // of each of its five stretches of 10 m: x = 177, 187, 197, 207, 217,
    // at the height of the valley line. West of that line the 5 degree
    // west wall lifts the eye onto the ground, and the east wall is then
    // seen from higher up and farther off: within the 150 m scanned it
    // reaches 13.1 degrees from x = 187 and 14.4 from x = 197, under and
    // over the sun at 13.94. So the two western points are lit and the
    // three others shaded. Points at the ends of the stretches (172 to
    // 212) would give two shaded.
    auto component = configured(
        valley("valley_15", 15.0, 5.0),
        writeTargets("across", "id,x,y,z\nA,172,200,0\nA,222,200,0\n"),
        "2001-09-22 07:30", "2001-09-22 07:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"sample_spacing", {{"values", {10.0}}}},
         {"output_folder", {{"values", {(s_folder / "across_out").string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> table =
        lines(s_folder / "across_out" / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    EXPECT_EQ(table[1].substr(0, 4), "A,5,");
    EXPECT_NEAR(value(*component, "shade_factor"), 0.6, 1e-12);
}

TEST_F(TerrainRadiationTest, TheShadeOfOpenGroundIsExactlyZeroAllDay)
{
    // Five points on level ground, every minute from 07:00 to 17:00. A share
    // that rounds above one gives a shade below zero, which a model may refuse.
    auto component = configured(
        level(),
        writeTargets("open", "id,x,y\nA,172,200\nA,222,200\n"),
        "2001-09-22 07:00", "2001-09-22 17:00",
        {{"time_step", {{"values", {60.0}}}},
         {"sample_spacing", {{"values", {10.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    int shaded = 0, steps = 0;
    while (component->status() == Status::Updated && steps < 1000)
    {
        shaded += value(*component, "shade_factor") != 0.0 ? 1 : 0;
        component->update();
        ++steps;
    }
    EXPECT_EQ(component->status(), Status::Done);
    EXPECT_EQ(steps, 600);
    EXPECT_EQ(shaded, 0);
}

TEST_F(TerrainRadiationTest, AWideLineIsSampledAcrossItsWidth)
{
    // 1,000 m of line at 100 m spacing with 3 points across a width of
    // 30 m: 30 sample points. A point target stays one point.
    const std::string terrain = writeTerrain(
        "level_wide", 300, 5.0, [](double, double) { return 100.0; });
    auto component = configured(
        terrain,
        writeTargets("wide", "id,x,y,width\nA,250,750,30\nA,1250,750,30\n"
                             "B,750,400,30\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {100.0}}}},
         {"output_folder", {{"values", {(s_folder / "wide_out").string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> table =
        lines(s_folder / "wide_out" / "targets.csv");
    ASSERT_EQ(table.size(), 3u);
    EXPECT_EQ(table[1].substr(0, 5), "A,30,");
    EXPECT_EQ(table[2].substr(0, 4), "B,1,");
    EXPECT_EQ(values(*component, "sky_view_factor").size(), 2u);
}

TEST_F(TerrainRadiationTest, TheSamplesAcrossAWidthStandOnBothSidesOfTheLine)
{
    // A line along the valley, 40 m wide, with two points across: 10 m
    // west and 10 m east of the valley line. In the morning the west one
    // sees the sun over the east wall and the east one, standing on that
    // wall, does not (see the test of the share of points above).
    auto component = configured(
        valley("valley_15", 15.0, 5.0),
        writeTargets("along",
                     "id,x,y,z,width\nA,200,195,0,40\nA,200,205,0,40\n"),
        "2001-09-22 07:30", "2001-09-22 07:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"cross_samples", {{"values", {2}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "shade_factor"), 0.5, 1e-12);
}

// ── The measured shortwave ────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, OnOpenGroundTheMeasuredShortwaveArrivesWhole)
{
    // 2452174.5 is 2001-09-22 00:00; the series holds 600 W/m2 all day.
    auto component = configured(
        level(), writeTargets("center", kCenter), "2001-09-22 12:00",
        "2001-09-22 12:00",
        {{"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {600.0, 600.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "shortwave_factor"), 1.0, 1e-12);
    EXPECT_NEAR(value(*component, "shortwave_incident"), 600.0, 1e-9);
    EXPECT_NEAR(value(*component, "shortwave_reflected"), 0.0, 1e-12);
    EXPECT_NEAR(value(*component, "shortwave_direct") +
                    value(*component, "shortwave_diffuse"),
                600.0, 1e-9);
}

TEST_F(TerrainRadiationTest, InTheShadeOnlyDiffuseAndReflectedLightArrive)
{
    // The morning of the 15 degree east wall, with 300 W/m2 measured.
    auto component = configured(
        valley("valley_15", 15.0, 5.0), writeTargets("center", kCenter),
        "2001-09-22 07:30", "2001-09-22 07:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {300.0, 300.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    ASSERT_DOUBLE_EQ(value(*component, "shade_factor"), 1.0);
    EXPECT_DOUBLE_EQ(value(*component, "shortwave_direct"), 0.0);
    const double diffuse = value(*component, "shortwave_diffuse");
    const double reflected = value(*component, "shortwave_reflected");
    EXPECT_GT(diffuse, 0.0);
    EXPECT_LT(diffuse, 300.0);
    EXPECT_NEAR(value(*component, "shortwave_incident"), diffuse + reflected,
                1e-9);
}

TEST_F(TerrainRadiationTest, TheSplitFollowsErbsAndThePartsAddUp)
{
    // In the 30 degree cone at noon (sun 53.6 degrees high, so the direct
    // beam arrives whole) with the sky view s = 0.75 and albedo a = 0.2,
    // the factor is (1 - d) + d s + a (1 - s). pvlib's erbs() gives the
    // diffuse share d for 22 September 2001 at this sun: 0.2000 for
    // 800 W/m2 and 0.9635 for 300 W/m2 (clearness 0.733 and 0.275 with its
    // solar constant of 1366.1; this component uses 1361, which lowers
    // the first by 0.005).
    const std::string terrain =
        writeTerrain("cone", 400, 1.0, [](double x, double y) {
            return std::hypot(x - 200.0, y - 200.0) * std::tan(30.0 * kRadian);
        });
    const std::string targets = writeTargets("center", kCenter);
    const double expected[][2] = {{800.0, 0.2000}, {300.0, 0.9635}};
    for (const auto &c : expected)
    {
        // A 10 minute step tried every minute: the sun's height is the
        // mean of the ten, 53.6 degrees still.
        auto component = configured(
            terrain, targets, "2001-09-22 12:00", "2001-09-22 12:00",
            {{"search_distance", {{"values", {150.0}}}},
             {"terrain_reflection", {{"values", {"uniform"}}}},
             {"time_step", {{"values", {600.0}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {c[0], c[0]}}}}});
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        const double sky = value(*component, "sky_view_factor");
        const double factor = value(*component, "shortwave_factor");
        const double share = (1.0 + 0.2 * (1.0 - sky) - factor) / (1.0 - sky);
        EXPECT_NEAR(share, c[1], 0.01) << c[0];

        const double direct = value(*component, "shortwave_direct");
        const double diffuse = value(*component, "shortwave_diffuse");
        const double reflected = value(*component, "shortwave_reflected");
        EXPECT_NEAR(direct, c[0] * (1.0 - share), 1e-9);
        EXPECT_NEAR(diffuse, c[0] * share * sky, 1e-9);
        EXPECT_NEAR(reflected, c[0] * 0.2 * (1.0 - sky), 1e-9);
        EXPECT_NEAR(value(*component, "shortwave_incident"),
                    direct + diffuse + reflected, 1e-9);
        EXPECT_NEAR(value(*component, "shortwave_incident"), c[0] * factor,
                    1e-9);
    }
}

TEST_F(TerrainRadiationTest, AVeryClearAndAVeryDullSkyTakeErbsEndValues)
{
    // Above a clearness of 0.8 the diffuse share is 0.165; at a clearness
    // of 0.101 it is 1 - 0.09 x 0.101 = 0.9909. At noon on 22 September
    // 2001 the shortwave above the air is 1,088 W/m2 on level ground here,
    // so 1,000 W/m2 is a clearness of 0.92, and 110 W/m2 one of 0.101.
    const std::string terrain =
        writeTerrain("cone", 400, 1.0, [](double x, double y) {
            return std::hypot(x - 200.0, y - 200.0) * std::tan(30.0 * kRadian);
        });
    const std::string targets = writeTargets("center", kCenter);
    const double expected[][3] = {{1000.0, 0.165, 1e-9}, {110.0, 0.9909, 2e-4}};
    for (const auto &c : expected)
    {
        auto component = configured(
            terrain, targets, "2001-09-22 12:00", "2001-09-22 12:00",
            {{"search_distance", {{"values", {150.0}}}},
             {"terrain_albedo", {{"values", {0.0}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {c[0], c[0]}}}}});
        component->prepare();
        const double sky = value(*component, "sky_view_factor");
        const double factor = value(*component, "shortwave_factor");
        EXPECT_NEAR((1.0 - factor) / (1.0 - sky), c[1], c[2]) << c[0];
    }
}

TEST_F(TerrainRadiationTest, AConnectedInputGivesTheShortwaveAndWinsOverTheSeries)
{
    // A second instance on level ground, given 600 by its own series, feeds
    // shortwave_above with the one value of its shortwave_incident; both
    // targets on open ground receive it, and the series argument, which
    // says 300, is not used.
    {
        auto source = configured(
            level(), writeTargets("one", "id,x,y\nS,200,200\n"),
            "2001-09-22 12:00", "2001-09-22 12:00",
            {{"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {600.0, 600.0}}}}});
        source->prepare();
        ASSERT_EQ(source->status(), Status::Updated);
        ASSERT_NEAR(value(*source, "shortwave_incident"), 600.0, 1e-9);

        auto component = configured(
            level(), writeTargets("two", "id,x,y\nA,150,200\nB,250,200\n"),
            "2001-09-22 12:00", "2001-09-22 12:00",
            {{"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {300.0, 300.0}}}}});
        IInput *in = nullptr;
        for (IInput *candidate : component->inputs())
            if (candidate->id() == "shortwave_above")
                in = candidate;
        ASSERT_NE(in, nullptr);
        IOutput *out = nullptr;
        for (IOutput *candidate : source->outputs())
            if (candidate->id() == "shortwave_incident")
                out = candidate;
        ASSERT_NE(out, nullptr);
        ASSERT_TRUE(in->setProvider(out));
        out->addConsumer(in);
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        const std::vector<double> incident =
            values(*component, "shortwave_incident");
        ASSERT_EQ(incident.size(), 2u);
        EXPECT_NEAR(incident[0], 600.0, 1e-9);
        EXPECT_NEAR(incident[1], 600.0, 1e-9);
    }
}

TEST_F(TerrainRadiationTest, WithoutMeasuredShortwaveOnlyTheFactorsAreGiven)
{
    const std::string terrain =
        writeTerrain("cone", 400, 1.0, [](double x, double y) {
            return std::hypot(x - 200.0, y - 200.0) * std::tan(30.0 * kRadian);
        });
    auto component =
        configured(terrain, writeTargets("center", kCenter),
                   "2001-09-22 12:00", "2001-09-22 12:00",
                   {{"search_distance", {{"values", {150.0}}}},
                    {"terrain_albedo", {{"values", {0.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_TRUE(std::isnan(value(*component, "shortwave_incident")));
    EXPECT_TRUE(std::isnan(value(*component, "shortwave_direct")));
    // A clear sky: clearness 0.75, for which Erbs gives 0.1831.
    const double sky = value(*component, "sky_view_factor");
    EXPECT_NEAR((1.0 - value(*component, "shortwave_factor")) / (1.0 - sky),
                0.1831, 2e-4);
}

TEST_F(TerrainRadiationTest, TheDefaultsAreDiscAndARingRoundTheSun)
{
    const std::map<std::string, std::string> expected = {
        {"diffuse_model", "disc"}, {"diffuse_sky", "ring"}};
    size_t found = 0;
    auto component = create();
    for (IArgument *argument : component->arguments())
    {
        const auto at = expected.find(argument->id());
        if (at == expected.end())
            continue;
        std::string text, message;
        ASSERT_TRUE(argument->serialize(IArgument::ArgumentInputType::JSON,
                                        text, message))
            << message;
        EXPECT_NE(text.find('"' + at->second + '"'), std::string::npos) << text;
        ++found;
    }
    EXPECT_EQ(found, expected.size());
}

TEST_F(TerrainRadiationTest, TheSplitCanFollowDisc)
{
    // On level ground the direct shortwave is the direct share of what is
    // measured. The diffuse shares are pvlib's disc() with the relative air
    // mass, for the same sun and the same clearness index: 0.735, 0.276,
    // 0.055 and 2.76 at noon (sun 53.6 degrees up), 0.654, 0.218 and 0.763
    // at 08:00 (19.8 degrees), and 0.96 at 06:25 (0.9 degrees), where the
    // path through the air ends at 12 times the shortest.
    const std::string terrain = level();
    const std::string targets = writeTargets("center", kCenter);
    struct Case
    {
        const char *time;
        double measured, share, within;
    };
    const Case cases[] = {
        {"2001-09-22 12:00", 800.0, 0.22247, 1e-3},
        {"2001-09-22 12:00", 300.0, 0.94905, 1e-3},
        {"2001-09-22 12:00", 60.0, 1.0, 1e-12},
        {"2001-09-22 12:00", 3000.0, 0.76963, 1e-3},
        {"2001-09-22 08:00", 300.0, 0.17817, 1e-3},
        {"2001-09-22 08:00", 100.0, 1.0, 1e-12},
        {"2001-09-22 08:00", 350.0, 0.21591, 1e-3},
        {"2001-09-22 06:25", 20.0, 0.73038, 1e-2},
    };
    for (const Case &c : cases)
    {
        auto component = configured(
            terrain, targets, c.time, c.time,
            {{"diffuse_model", {{"values", {"disc"}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {c.measured, c.measured}}}}});
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        EXPECT_NEAR(1.0 - value(*component, "shortwave_direct") / c.measured,
                    c.share, c.within)
            << c.time << ' ' << c.measured;
        EXPECT_NEAR(value(*component, "shortwave_incident"), c.measured,
                    1e-9 * c.measured);
    }
}

TEST_F(TerrainRadiationTest, WithoutAnySunshineAllOfItIsDiffuse)
{
    // Nothing measured by day, as under a stuck sensor: the factor is that
    // of the sky alone, not a division by zero.
    for (const char *model : {"disc", "erbs"})
    {
        auto component = configured(
            valley("valley_35_20", 35.0, 20.0),
            writeTargets("center", kCenter), "2001-09-22 12:00",
            "2001-09-22 12:00",
            {{"search_distance", {{"values", {150.0}}}},
             {"diffuse_model", {{"values", {model}}}},
             {"diffuse_sky", {{"values", {"ring"}}}},
             {"terrain_albedo", {{"values", {0.0}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        EXPECT_NEAR(value(*component, "shortwave_factor"),
                    value(*component, "sky_view_factor"), 1e-12)
            << model;
        EXPECT_DOUBLE_EQ(value(*component, "shortwave_incident"), 0.0);
    }
}

TEST_F(TerrainRadiationTest, TheRingRoundTheSunIsShadedWithTheSun)
{
    // Part of the diffuse light comes from round the sun: the beam over the
    // sun's strength above the air, 1,361 x 0.993 W/m2 on 22 September
    // (Hay and Davies 1980). It reaches the water when the sun does; the
    // rest comes through the open share of the sky.
    struct Case
    {
        const char *time;
        double eastWall, measured, arrives;
    };
    const Case cases[] = {
        {"2001-09-22 07:30", 15.0, 300.0, 0.0}, // The sun behind the wall,
        {"2001-09-22 12:00", 35.0, 800.0, 1.0}, // over the valley,
        {"2001-09-22 00:00", 35.0, 300.0, 0.0}, // and down.
    };
    for (const Case &c : cases)
    {
        const std::map<std::string, nlohmann::json> more = {
            {"search_distance", {{"values", {150.0}}}},
            {"diffuse_sky", {{"values", {"ring"}}}},
            {"shortwave_above_series",
             {{"times", {2452174.5, 2452175.5}},
              {"values", {c.measured, c.measured}}}}};
        const std::string targets = writeTargets("center", kCenter);
        auto open = configured(level(), targets, c.time, c.time, more);
        open->prepare();
        ASSERT_EQ(open->status(), Status::Updated);
        const double beam = value(*open, "shortwave_direct");
        const double diffuse = value(*open, "shortwave_diffuse");
        EXPECT_NEAR(beam + diffuse, c.measured, 1e-9);
        const double up =
            std::sin(value(*open, "solar_elevation") * kRadian);
        const double ring = up > 0.0 ? beam / up / (1361.0 * 0.993) : 0.0;
        if (up > 0.0)
            EXPECT_GT(ring, 0.1);

        const std::string name =
            c.eastWall > 20.0 ? "valley_35_20" : "valley_15";
        auto component = configured(
            valley(name, c.eastWall, c.eastWall > 20.0 ? 20.0 : 5.0), targets,
            c.time, c.time, more);
        component->prepare();
        ASSERT_EQ(component->status(), Status::Updated);
        ASSERT_DOUBLE_EQ(value(*component, "direct_factor"), c.arrives);
        const double sky = value(*component, "sky_view_factor");
        const double part = ring * c.arrives + (1.0 - ring) * sky;
        EXPECT_NEAR(value(*component, "diffuse_factor"), part, 1e-3) << c.time;
        EXPECT_NEAR(value(*component, "shortwave_diffuse"), diffuse * part,
                    1e-3 * c.measured);
        EXPECT_NEAR(value(*component, "shortwave_direct"), beam * c.arrives,
                    1e-9);
        const double incident = value(*component, "shortwave_incident");
        EXPECT_NEAR(incident,
                    value(*component, "shortwave_direct") +
                        value(*component, "shortwave_diffuse") +
                        value(*component, "shortwave_reflected"),
                    1e-9);
        EXPECT_NEAR(value(*component, "shortwave_factor") * c.measured,
                    incident, 1e-9);
    }
}

TEST_F(TerrainRadiationTest, WithoutMeasuredShortwaveTheRingIsThatOfAClearSky)
{
    // Clearness 0.75, for which Erbs gives a diffuse share of 0.1831: the
    // beam is 0.8169 x 0.75 of the sun's strength above the air.
    auto component = configured(
        valley("valley_15", 15.0, 5.0), writeTargets("center", kCenter),
        "2001-09-22 07:30", "2001-09-22 07:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"diffuse_sky", {{"values", {"ring"}}}},
         {"terrain_albedo", {{"values", {0.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    ASSERT_DOUBLE_EQ(value(*component, "shade_factor"), 1.0);
    const double sky = value(*component, "sky_view_factor");
    const double even = (1.0 - 0.8169 * 0.75) * sky;
    EXPECT_NEAR(value(*component, "diffuse_factor"), even, 2e-4);
    EXPECT_NEAR(value(*component, "shortwave_factor"), 0.1831 * even, 1e-4);
}

TEST_F(TerrainRadiationTest, MeasuredDiffuseLightReplacesTheFormula)
{
    // Targets on level ground with 600 W/m2 of sunshine: 90 of it
    // diffuse; more diffuse than there is in all, which is all of it; less
    // than nothing, which is none; and no value, where the formula answers
    // as it does in the second run, which has no measured diffuse light. A
    // fifth has no sunshine at all.
    const std::string targets = writeTargets(
        "five", "id,x,y\nA,190,200\nB,195,200\nC,200,200\nD,205,200\n"
                "E,210,200\n");
    Feed sun({600.0, 600.0, 600.0, 600.0, 0.0}),
        diffuse({90.0, 700.0, -5.0, std::nan(""), 0.0});
    auto component = configured(level(), targets, "2001-09-22 12:00",
                                "2001-09-22 12:00");
    connect(*component, "shortwave_above", sun);
    connect(*component, "diffuse_above", diffuse);
    const auto told = std::make_shared<Told>();
    component->connect(told);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NE(told->message.find("diffuse_above"), std::string::npos)
        << told->message;
    auto formula = configured(level(), targets, "2001-09-22 12:00",
                              "2001-09-22 12:00");
    connect(*formula, "shortwave_above", sun);
    formula->prepare();
    const double split = values(*formula, "shortwave_diffuse")[3];
    EXPECT_GT(split, 100.0);
    const std::vector<double> found = values(*component, "shortwave_diffuse");
    EXPECT_NEAR(found[0], 90.0, 1e-9);
    EXPECT_NEAR(found[1], 600.0, 1e-9);
    EXPECT_NEAR(found[2], 0.0, 1e-9);
    EXPECT_NEAR(found[3], split, 1e-9);
    const std::vector<double> direct = values(*component, "shortwave_direct");
    for (size_t t = 0; t < 4; ++t)
        EXPECT_NEAR(direct[t], 600.0 - found[t], 1e-9);
    EXPECT_NEAR(values(*component, "shortwave_factor")[4], 1.0, 1e-12);
}

TEST_F(TerrainRadiationTest, MeasuredDiffuseLightNeedsTheWholeToo)
{
    // Without the whole there is nothing to take the direct light from.
    Feed diffuse({90.0});
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 12:00", "2001-09-22 12:00");
    connect(*component, "diffuse_above", diffuse);
    const auto told = std::make_shared<Told>();
    component->connect(told);
    component->prepare();
    EXPECT_EQ(component->status(), Status::Failed);
    EXPECT_NE(told->message.find("shortwave_above"), std::string::npos)
        << told->message;
}

// ── The light the terrain reflects ────────────────────────────────────────

TEST_F(TerrainRadiationTest, ASunlitSlopeReflectsTheLightThatMeetsIt)
{
    // A slope of 25 degrees that looks south, at noon: the beam meets it
    // more squarely than level ground, so it reflects more than open
    // ground would. It also sees itself: the light goes back and forth.
    const std::filesystem::path folder = s_folder / "reflect_noon_out";
    std::filesystem::remove_all(folder);
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"terrain_albedo", {{"values", {0.3}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {800.0, 800.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 1u);
    EXPECT_NEAR(faces[0].albedo, 0.3, 1e-9);
    const double view = value(*component, "sky_view_factor");
    const double direct = value(*component, "shortwave_direct");
    const double diffuse = value(*component, "shortwave_diffuse") / view;
    const double beam =
        direct / std::sin(value(*component, "solar_elevation") * kRadian);
    const double expected = reflectedBy(
        faces, bounced(faces, {beam * cosineOn(*component, 180.0, 25.0) +
                               diffuse * faces[0].sky}));
    const double reflected = value(*component, "shortwave_reflected");
    EXPECT_NEAR(reflected, expected, 0.02);
    EXPECT_GT(reflected, 1.1 * 800.0 * 0.3 * (1.0 - view));
    const double incident = value(*component, "shortwave_incident");
    EXPECT_NEAR(incident, direct + diffuse * view + reflected, 1e-9);
    EXPECT_NEAR(value(*component, "shortwave_factor") * 800.0, incident,
                1e-9);
}

TEST_F(TerrainRadiationTest, TheBeamOnTheRockIsNoStrongerThanTheSunAboveTheAir)
{
    // A measurement can be more than the sun gives above the air: near
    // sunrise, where the mean of an hour is put against the sun of a
    // minute. Here 3,000 W/m2 at noon, against 1,361 x 0.992 (the distance
    // of the sun on 22 September) square to the beam. Erbs leaves 0.165 of
    // it diffuse; the rock's beam ends at the sun's own.
    const std::filesystem::path folder = s_folder / "reflect_strong_out";
    std::filesystem::remove_all(folder);
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {3000.0, 3000.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 1u);
    const double expected = reflectedBy(
        faces, bounced(faces, {1361.0 * 0.992 *
                                   cosineOn(*component, 180.0, 25.0) +
                               0.165 * 3000.0 * faces[0].sky}));
    EXPECT_NEAR(value(*component, "shortwave_reflected"), expected,
                0.005 * expected);
}

TEST_F(TerrainRadiationTest, TheRingLightsTheRockThatFacesTheSun)
{
    // The slope of the test above: the light from round the sun meets it at
    // the angle of the beam, the rest comes through its own sky view.
    const std::filesystem::path folder = s_folder / "reflect_ring_out";
    std::filesystem::remove_all(folder);
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"diffuse_sky", {{"values", {"ring"}}}},
         {"terrain_albedo", {{"values", {0.3}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {800.0, 800.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 1u);
    const double up = std::sin(value(*component, "solar_elevation") * kRadian);
    const double direct = value(*component, "shortwave_direct");
    const double diffuse = 800.0 - direct;
    const double ring = direct / up / (1361.0 * 0.993);
    EXPECT_GT(ring, 0.5);
    const double towards = (direct + diffuse * ring) / up;
    const double expected = reflectedBy(
        faces, bounced(faces, {towards * cosineOn(*component, 180.0, 25.0) +
                               diffuse * (1.0 - ring) * faces[0].sky}));
    EXPECT_NEAR(value(*component, "shortwave_reflected"), expected, 0.02);
}

TEST_F(TerrainRadiationTest, RockInTheShadeReflectsOnlyWhatReachesIt)
{
    // 08:00, the sun 19 degrees up in the east. The west wall of 20 degrees
    // looks at it. Behind an east wall of 60 degrees both walls have only
    // the sky's light; behind one of 5 degrees the west wall is in the sun
    // and reflects several times as much.
    const auto run = [&](const std::string &name, double eastWall,
                         bool sunny) {
        const std::filesystem::path folder = s_folder / (name + "_light");
        std::filesystem::remove_all(folder);
        auto component = configured(
            valley(name, eastWall, 20.0), writeTargets("center", kCenter),
            "2001-09-22 08:00", "2001-09-22 08:00",
            {{"search_distance", {{"values", {150.0}}}},
             {"output_folder", {{"values", {folder.string()}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {300.0, 300.0}}}}});
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        const std::vector<RockFace> faces = rockFaces(folder);
        const double diffuse = value(*component, "shortwave_diffuse") /
                               value(*component, "sky_view_factor");
        const double beam =
            (300.0 - diffuse) /
            std::sin(value(*component, "solar_elevation") * kRadian);
        std::vector<double> light;
        for (const RockFace &face : faces)
        {
            // The west wall looks east; the walls' own steepness counts,
            // not the band it is sorted into.
            const double slope = face.aspect < 180 ? 20.0 : eastWall;
            light.push_back(diffuse * face.sky +
                            (sunny ? beam * cosineOn(*component, face.aspect,
                                                     slope)
                                   : 0.0));
        }
        // The cell next to the valley line stands for most of a wall, and
        // its slope mixes both walls: 17 degrees instead of 20, which takes
        // 6 percent off the beam it receives.
        const double reflected = value(*component, "shortwave_reflected");
        EXPECT_NEAR(reflected, reflectedBy(faces, bounced(faces, light)),
                    0.05 * reflected)
            << name;
        return reflected / (1.0 - value(*component, "sky_view_factor"));
    };
    const double shaded = run("valley_60_20", 60.0, false);
    const double sunlit = run("valley_5_20", 5.0, true);
    EXPECT_LT(shaded, 0.5 * 0.2 * 300.0);
    EXPECT_GT(sunlit, 3.0 * shaded);
}

TEST_F(TerrainRadiationTest, WhiteRockUnderADullSkyTakesNoLightAway)
{
    // Under an even sky, terrain that reflects everything looks as bright
    // as the sky: the target receives what open ground does. The albedo
    // comes from a raster that another component holds.
    Grid white(400, [](double, double) { return 1.0; });
    auto component = configured(
        valley("valley_35_20", 35.0, 20.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.1, 0.1}}}}});
    std::string message;
    for (IArgument *argument : component->arguments())
        if (argument->id() == "terrain_albedo_map")
            ASSERT_TRUE(argument->initialize(white, message)) << message;
    component->initialize();
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_LT(value(*component, "sky_view_factor"), 0.9);
    EXPECT_NEAR(value(*component, "shortwave_factor"), 1.0, 1e-4);
}

TEST_F(TerrainRadiationTest, EachRockFaceHasTheAlbedoOfItsPlace)
{
    // The east wall is bright, the west wall dark, and the map ends in the
    // north, where terrain_albedo holds. A target far from that edge sees
    // the map's values only; one north of it, terrain_albedo only.
    const std::string terrain = valley("valley_35_20", 35.0, 20.0);
    const std::string map =
        writeTerrain("albedo_map", 300, 1.0,
                     [](double x, double) { return x > 200.0 ? 0.45 : 0.1; });
    const std::filesystem::path folder = s_folder / "albedo_map_out";
    std::filesystem::remove_all(folder);
    auto component = configured(
        terrain,
        writeTargets("albedo_map_targets", "id,x,y\nS,200,150\nN,200,360\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {35.0}}}},
         {"terrain_albedo", {{"values", {0.2}}}},
         {"terrain_albedo_map", {{"values", {map}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {110.0, 110.0}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    int bright = 0, dark = 0;
    const std::vector<RockFace> south = rockFaces(folder, "S");
    for (const RockFace &face : south)
        if (face.aspect == 270)
        {
            EXPECT_NEAR(face.albedo, 0.45, 0.01);
            ++bright;
        }
        else if (face.aspect == 90)
        {
            EXPECT_NEAR(face.albedo, 0.1, 0.01);
            ++dark;
        }
    EXPECT_GT(bright, 0);
    EXPECT_GT(dark, 0);
    const std::vector<RockFace> north = rockFaces(folder, "N");
    ASSERT_FALSE(north.empty());
    for (const RockFace &face : north)
        EXPECT_NEAR(face.albedo, 0.2, 1e-9);

    // A clearness of 0.101: nearly all the light is diffuse.
    const double diffuse = values(*component, "shortwave_diffuse")[0] /
                           values(*component, "sky_view_factor")[0];
    const double beam =
        (110.0 - diffuse) /
        std::sin(value(*component, "solar_elevation") * kRadian);
    std::vector<double> light;
    for (const RockFace &face : south)
        light.push_back(diffuse * face.sky +
                        beam * cosineOn(*component, face.aspect,
                                        face.aspect == 270  ? 35.0
                                        : face.aspect == 90 ? 20.0
                                                            : 27.0));
    const double reflected = values(*component, "shortwave_reflected")[0];
    EXPECT_NEAR(reflected, reflectedBy(south, bounced(south, light)),
                0.01 * reflected);
}

TEST_F(TerrainRadiationTest, AMapThatIsNoAlbedoIsRefused)
{
    const std::string terrain = valley("valley_35_20", 35.0, 20.0);
    const std::string targets = writeTargets("center", kCenter);
    const std::string maps[] = {
        // Whole numbers that must be divided first.
        writeTerrain("albedo_scaled", 400, 1.0,
                     [](double, double) { return 2000.0; }),
        // Another place: no value anywhere.
        writeTerrain("albedo_elsewhere", 100, 1.0,
                     [](double, double) { return 0.3; }, 5000.0, 5000.0),
        (s_folder / "no_such_map.tif").string()};
    for (const std::string &map : maps)
    {
        auto component =
            configured(terrain, targets, "2001-09-22 12:00",
                       "2001-09-22 12:00",
                       {{"search_distance", {{"values", {150.0}}}},
                        {"terrain_albedo_map", {{"values", {map}}}}});
        ASSERT_EQ(component->status(), Status::Initialized);
        const auto told = std::make_shared<Told>();
        component->connect(told);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Failed) << map;
        EXPECT_NE(told->message.find("terrain_albedo_map"), std::string::npos)
            << told->message;
    }
}

// ── Longwave and rock ─────────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, WithoutWeatherThereIsNoLongwave)
{
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 12:00", "2001-09-22 12:00");
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_TRUE(std::isnan(value(*component, "longwave_sky")));
    EXPECT_TRUE(std::isnan(value(*component, "longwave_terrain")));
    EXPECT_TRUE(std::isnan(value(*component, "longwave_incident")));
    EXPECT_TRUE(std::isnan(value(*component, "terrain_temperature")));
}

TEST_F(TerrainRadiationTest, AirTemperatureAloneGivesNoLongwave)
{
    // The sky's longwave needs the humidity or a measurement.
    Feed air({20.0});
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 12:00", "2001-09-22 12:00",
                                {{"rock_temperature", {{"values", {"air"}}}}});
    connect(*component, "air_temperature", air);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_TRUE(std::isnan(value(*component, "longwave_incident")));
}

TEST_F(TerrainRadiationTest, TheRocksEnergyBalanceNeedsMeasuredShortwave)
{
    Feed air({20.0}), humidity({50.0});
    auto component = configured(level(), writeTargets("center", kCenter),
                                "2001-09-22 12:00", "2001-09-22 12:00");
    connect(*component, "air_temperature", air);
    connect(*component, "relative_humidity", humidity);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_TRUE(std::isnan(value(*component, "longwave_incident")));
}

TEST_F(TerrainRadiationTest, WithTheRockAtAirTemperatureTheViewIsSharedBetweenSkyAndRock)
{
    // Inside a cone of 30 degrees the sky fills 0.75 of the view. Measured
    // sky longwave 300: 225 arrives. The rock fills 0.25 and radiates at
    // 20 degC with emissivity 0.92: 0.25 x 0.92 x 418.766 = 96.316.
    const std::string terrain =
        writeTerrain("cone", 400, 1.0, [](double x, double y) {
            return std::hypot(x - 200.0, y - 200.0) * std::tan(30.0 * kRadian);
        });
    const std::filesystem::path folder = s_folder / "rock_air_out";
    std::filesystem::remove_all(folder);
    Feed air({20.0}), sky({300.0});
    auto component =
        configured(terrain, writeTargets("center", kCenter),
                   "2001-09-22 12:00", "2001-09-22 12:02",
                   {{"search_distance", {{"values", {150.0}}}},
                    {"rock_temperature", {{"values", {"air"}}}},
                    {"terrain_reflection", {{"values", {"uniform"}}}},
                    {"output_folder", {{"values", {folder.string()}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const double view = value(*component, "sky_view_factor");
    EXPECT_NEAR(view, 0.75, 0.002);
    const double black = kStefan * std::pow(20.0 + kKelvin, 4);
    EXPECT_NEAR(black, 418.766, 0.001);
    EXPECT_NEAR(value(*component, "longwave_sky"), view * 300.0, 1e-9);
    EXPECT_NEAR(value(*component, "longwave_terrain"),
                (1.0 - view) * 0.92 * black, 1e-9);
    EXPECT_NEAR(value(*component, "longwave_incident"),
                view * 300.0 + (1.0 - view) * 0.92 * black, 1e-9);
    EXPECT_NEAR(value(*component, "terrain_temperature"), 20.0, 1e-9);

    // The air warms: the rock follows at once.
    air.set({30.0});
    component->update();
    EXPECT_NEAR(value(*component, "terrain_temperature"), 30.0, 1e-9);
    EXPECT_NEAR(value(*component, "longwave_terrain"),
                (1.0 - view) * 0.92 * kStefan * std::pow(30.0 + kKelvin, 4),
                1e-9);
    component->finish();
    const std::vector<std::string> table =
        lines(folder / "longwave_incident.csv");
    ASSERT_EQ(table.size(), 3u);
    EXPECT_EQ(table[0], "Datetime,A");
    EXPECT_EQ(lines(folder / "longwave_sky.csv").size(), 3u);
    EXPECT_EQ(lines(folder / "longwave_terrain.csv").size(), 3u);
    EXPECT_EQ(lines(folder / "terrain_temperature.csv").size(), 3u);
    EXPECT_FALSE(std::filesystem::exists(folder / "rock_faces.csv"));
}

TEST_F(TerrainRadiationTest, TheSkysLongwaveFollowsHumidityAndCloud)
{
    // 20 degC and 50 %: vapor pressure 11.6630 hPa, clear-sky emissivity
    // 1.24 (11.6630 / 293.15)^(1/7) = 0.78231, longwave 327.607 W/m2.
    // With 0.4 of the sky under cloud: (0.4 + 0.6 x 0.78231) x 418.766 =
    // 364.070 W/m2.
    Feed air({20.0}), humidity({50.0}), cloud({0.4});
    const auto run = [&](bool clouded) {
        auto component =
            configured(level(), writeTargets("center", kCenter),
                       "2001-09-22 12:00", "2001-09-22 12:00",
                       {{"rock_temperature", {{"values", {"air"}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "relative_humidity", humidity);
        if (clouded)
            connect(*component, "cloud_cover", cloud);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        EXPECT_DOUBLE_EQ(value(*component, "longwave_terrain"), 0.0);
        return value(*component, "longwave_incident");
    };
    EXPECT_NEAR(run(false), 327.607, 0.002);
    EXPECT_NEAR(run(true), 364.070, 0.002);
}

TEST_F(TerrainRadiationTest, TheSkysFormulaCanBeChosenAndFitted)
{
    // 20 degC and 50 %: 11.6630 hPa, a black body sends 418.766 W/m2.
    // Brunt: 0.6 + 0.0027 sqrt(1166.3 Pa) = 0.69221; Swinbank:
    // 0.937e-5 x 293.15^2 = 0.80523, without any humidity.
    struct Case
    {
        const char *model;
        double coefficient; //!< Not a number: as published.
        double cloud;
        double expected;
    };
    const Case cases[] = {{"brutsaert", std::nan(""), 0.0, 327.607},
                          {"brutsaert", 1.285, 0.0, 339.496},
                          {"brunt", std::nan(""), 0.0, 289.873},
                          {"brunt", 0.655, 0.0, 312.905},
                          {"brunt", std::nan(""), 0.4, 341.430},
                          {"swinbank", std::nan(""), 0.0, 337.204}};
    for (const Case &c : cases)
    {
        Feed air({20.0}), humidity({50.0}), cloud({c.cloud});
        std::map<std::string, nlohmann::json> more = {
            {"rock_temperature", {{"values", {"air"}}}},
            {"sky_longwave_model", {{"values", {c.model}}}}};
        if (!std::isnan(c.coefficient))
            more["sky_emissivity_coefficient"] = {{"values", {c.coefficient}}};
        auto component =
            configured(level(), writeTargets("center", kCenter),
                       "2001-09-22 12:00", "2001-09-22 12:00", more);
        connect(*component, "air_temperature", air);
        connect(*component, "cloud_cover", cloud);
        if (std::string(c.model) != "swinbank")
            connect(*component, "relative_humidity", humidity);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        EXPECT_NEAR(value(*component, "longwave_incident"), c.expected, 0.003)
            << c.model << ' ' << c.coefficient << ' ' << c.cloud;
    }
}

TEST_F(TerrainRadiationTest, AMeasuredSkyLongwaveReplacesTheComputedOne)
{
    Feed air({20.0}), humidity({50.0}), sky({250.0});
    auto component =
        configured(level(), writeTargets("center", kCenter),
                   "2001-09-22 12:00", "2001-09-22 12:00",
                   {{"rock_temperature", {{"values", {"air"}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "relative_humidity", humidity);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "longwave_incident"), 250.0, 1e-9);
}

TEST_F(TerrainRadiationTest, EachTargetTakesItsOwnWeather)
{
    Feed air({10.0, 30.0}), sky({300.0});
    auto component = configured(
        level(), writeTargets("two", "id,x,y\nA,150,200\nB,250,200\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"rock_temperature", {{"values", {"air"}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<double> rock = values(*component, "terrain_temperature");
    ASSERT_EQ(rock.size(), 2u);
    EXPECT_NEAR(rock[0], 10.0, 1e-9);
    EXPECT_NEAR(rock[1], 30.0, 1e-9);
    const std::vector<double> incident =
        values(*component, "longwave_incident");
    EXPECT_NEAR(incident[0], 300.0, 1e-9);
    EXPECT_NEAR(incident[1], 300.0, 1e-9);
}

// Weather for three targets says nothing about which of them the two are, and
// a target without a value would have counted as 0.
TEST_F(TerrainRadiationTest, WeatherForAnotherNumberOfTargetsIsRefused)
{
    for (const std::vector<double> &weather :
         {std::vector<double>{10.0, 20.0, 30.0}, std::vector<double>{10.0, 20.0}})
    {
        const size_t targets = 5 - weather.size();
        Feed air(weather);
        auto component = configured(
            level(),
            writeTargets("some", targets == 2
                                     ? "id,x,y\nA,150,200\nB,250,200\n"
                                     : "id,x,y\nA,150,200\nB,200,200\nC,250,200\n"),
            "2001-09-22 12:00", "2001-09-22 12:00", {});
        connect(*component, "air_temperature", air);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Failed);
        ASSERT_FALSE(component->errors().empty());
        EXPECT_EQ(component->errors().back().message,
                  "air_temperature gets " + std::to_string(weather.size()) +
                      " values for " + std::to_string(targets) +
                      " targets; it takes one for all or one for each");
    }
}

TEST_F(TerrainRadiationTest, TheRockFacesFillWhatTheSkyLeavesOfTheView)
{
    // A valley with its east wall at 35 degrees and its west wall at 20:
    // the east wall looks west and fills (1 - cos 35) / 2 of the view, the
    // west wall looks east and fills (1 - cos 20) / 2. Each wall sees the
    // other across an angle of 180 - 35 - 20 degrees, which leaves it
    // (1 + cos 55) / 2 of the sky.
    const std::filesystem::path folder = s_folder / "rock_faces_out";
    std::filesystem::remove_all(folder);
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        valley("valley_35_20", 35.0, 20.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"rock_emissivity", {{"values", {1.0}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {500.0, 500.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);

    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_FALSE(faces.empty());
    double all = 0.0, west = 0.0, east = 0.0;
    const RockFace *eastWall = nullptr, *westWall = nullptr;
    for (const RockFace &face : faces)
    {
        all += face.share;
        if (face.aspect == 270)
        {
            west += face.share;
            if (!eastWall || face.share > eastWall->share)
                eastWall = &face;
        }
        if (face.aspect == 90)
        {
            east += face.share;
            if (!westWall || face.share > westWall->share)
                westWall = &face;
        }
    }
    const double view = value(*component, "sky_view_factor");
    EXPECT_NEAR(all, 1.0 - view, 1e-9);
    EXPECT_NEAR(west, (1.0 - std::cos(35.0 * kRadian)) / 2.0, 0.003);
    EXPECT_NEAR(east, (1.0 - std::cos(20.0 * kRadian)) / 2.0, 0.003);
    ASSERT_NE(eastWall, nullptr);
    ASSERT_NE(westWall, nullptr);
    EXPECT_EQ(eastWall->slope, 30);
    EXPECT_EQ(westWall->slope, 0);
    EXPECT_NEAR(eastWall->sky, (1.0 + std::cos(55.0 * kRadian)) / 2.0, 0.02);
    EXPECT_NEAR(westWall->sky, (1.0 + std::cos(55.0 * kRadian)) / 2.0, 0.02);

    // At the start the rock is at air temperature; black rock then sends
    // sigma T^4 through all of the view the sky leaves.
    EXPECT_NEAR(value(*component, "terrain_temperature"), 20.0, 1e-9);
    EXPECT_NEAR(value(*component, "longwave_terrain"),
                (1.0 - view) * kStefan * std::pow(20.0 + kKelvin, 4), 1e-6);
}

TEST_F(TerrainRadiationTest, RockAtARimSeesTheSkyOnlyAboveItsOwnPlane)
{
    // Level ground with a bench 2 m high to the east, and one scan line to
    // the east. It finds two cells: one on the rise, sloping 45 degrees,
    // and one on the rim, where the ground slopes 26.565 degrees (1 in 2)
    // and nothing stands higher. The rim's rock looks west and sees the
    // sky a free slope sees, (1 + cos 26.565) / 2 = 0.94721: the light
    // from behind its own plane does not count.
    const std::string terrain =
        writeTerrain("bench", 400, 1.0,
                     [](double x, double) { return x > 210.0 ? 2.0 : 0.0; });
    const std::filesystem::path folder = s_folder / "rock_rim_out";
    std::filesystem::remove_all(folder);
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        terrain, writeTargets("center", kCenter), "2001-09-22 12:00",
        "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"azimuth_count", {{"values", {4}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {500.0, 500.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 2u);
    // The rim: the flatter face. Its share is what the horizon grew by
    // there, from 1 in 10 to 2 in 11, over the four scan lines (less a
    // few parts in a hundred thousand for the earth's curve).
    EXPECT_EQ(faces[0].aspect, 270);
    EXPECT_EQ(faces[0].slope, 0);
    EXPECT_NEAR(faces[0].share, (4.0 / 125.0 - 1.0 / 101.0) / 4.0, 1e-6);
    EXPECT_NEAR(faces[0].sky, 0.94721, 0.002);
    EXPECT_EQ(faces[1].aspect, 270);
    EXPECT_EQ(faces[1].slope, 30);
    EXPECT_NEAR(faces[1].share, 1.0 / 101.0 / 4.0, 1e-6);
}

TEST_F(TerrainRadiationTest, AtNightTheRockCoolsBelowTheAirUnderAColdSky)
{
    // A slope of 25 degrees is all the rock the target sees. With no heat
    // storage its surface settles where what it takes up from the sky and
    // from itself equals what it radiates and passes to still air.
    const std::filesystem::path folder = s_folder / "rock_night_out";
    std::filesystem::remove_all(folder);
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 00:00", "2001-09-22 00:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"rock_conductivity", {{"values", {0.0}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    for (int i = 0; i < 30; ++i)
        component->update();
    EXPECT_EQ(component->status(), Status::Done);

    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 1u);
    EXPECT_EQ(faces[0].aspect, 180);
    EXPECT_EQ(faces[0].slope, 0);
    EXPECT_NEAR(faces[0].sky, (1.0 + std::cos(25.0 * kRadian)) / 2.0, 0.002);
    const std::vector<double> rock =
        balanced(faces, {0.0}, 300.0, 20.0 + kKelvin, 5.7, 0.92);
    EXPECT_LT(rock[0], 20.0 + kKelvin - 3.0);
    EXPECT_NEAR(value(*component, "terrain_temperature") + kKelvin, rock[0],
                0.02);
    const double glow = kStefan * std::pow(rock[0], 4);
    EXPECT_NEAR(value(*component, "longwave_terrain"),
                faces[0].share *
                    (0.92 * glow + 0.08 * (faces[0].sky * 300.0 +
                                           (1.0 - faces[0].sky) * glow)),
                0.05);
}

TEST_F(TerrainRadiationTest, TheSunWarmsTheRockByTheAngleItMeetsTheFace)
{
    // The same slope at midday, in a wind of 3 m/s (5.7 + 3.8 x 3 W/m2/K to
    // the air). The slope takes up 0.8 of the direct beam at the angle it
    // meets the face, of the diffuse light through its sky view, and of
    // what the terrain reflects through the rest.
    const std::filesystem::path folder = s_folder / "rock_noon_out";
    std::filesystem::remove_all(folder);
    Feed air({25.0}), sky({350.0}), wind({3.0});
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 12:00", "2001-09-22 12:30",
        {{"search_distance", {{"values", {150.0}}}},
         {"rock_conductivity", {{"values", {0.0}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {800.0, 800.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    connect(*component, "wind_speed", wind);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    for (int i = 0; i < 30; ++i)
        component->update();

    const std::vector<RockFace> faces = rockFaces(folder);
    ASSERT_EQ(faces.size(), 1u);
    const double elevation =
        value(*component, "solar_elevation") * kRadian;
    const double azimuth = value(*component, "solar_azimuth") * kRadian;
    EXPECT_DOUBLE_EQ(value(*component, "direct_factor"), 1.0);
    const double direct = value(*component, "shortwave_direct");
    const double diffuse = value(*component, "shortwave_diffuse") /
                           value(*component, "sky_view_factor");
    EXPECT_NEAR(direct + diffuse, 800.0, 1e-6);
    // The slope's normal points south and up.
    const double cosine =
        -std::sin(25.0 * kRadian) * std::cos(elevation) * std::cos(azimuth) +
        std::cos(25.0 * kRadian) * std::sin(elevation);
    EXPECT_GT(cosine, std::sin(elevation));
    const double sun =
        0.8 * (direct / std::sin(elevation) * cosine +
               diffuse * faces[0].sky +
               0.2 * 800.0 * (1.0 - faces[0].sky));
    const std::vector<double> rock =
        balanced(faces, {sun}, 350.0, 25.0 + kKelvin, 5.7 + 3.8 * 3.0, 0.92);
    EXPECT_GT(rock[0], 25.0 + kKelvin + 15.0);
    EXPECT_NEAR(value(*component, "terrain_temperature") + kKelvin, rock[0],
                0.1);
}

TEST_F(TerrainRadiationTest, TheRockTakesUpWhatTheAlbedoOfItsPlaceLeaves)
{
    // Half the light reflected, once by terrain_albedo and once by a map
    // that stands over a terrain_albedo of 0.2: the same rock temperature.
    const std::string map = writeTerrain(
        "albedo_half", 400, 1.0, [](double, double) { return 0.5; });
    const auto run = [&](double albedo, const std::string &byPlace) {
        Feed air({25.0}), sky({350.0});
        auto component = configured(
            southSlope("slope_25", 25.0), writeTargets("center", kCenter),
            "2001-09-22 12:00", "2001-09-22 12:30",
            {{"search_distance", {{"values", {150.0}}}},
             {"terrain_albedo", {{"values", {albedo}}}},
             {"terrain_albedo_map", {{"values", {byPlace}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {800.0, 800.0}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "longwave_above", sky);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        for (int i = 0; i < 30; ++i)
            component->update();
        return value(*component, "terrain_temperature");
    };
    const double half = run(0.5, "");
    EXPECT_NEAR(run(0.2, map), half, 1e-9);
    EXPECT_GT(run(0.2, ""), half + 3.0);
}

TEST_F(TerrainRadiationTest, AWallAcrossTheValleyKeepsTheMorningSunOffTheRock)
{
    // 08:00: the sun stands about 19 degrees up in the east. The west wall
    // looks east and would be in full sun, but an east wall of 60 degrees
    // hides the sun from it: the rock settles as with diffuse light only.
    // With the east wall at 5 degrees the sun reaches it and it is much
    // warmer.
    const auto run = [&](const std::string &name, double eastWall,
                         const char *reflection,
                         std::vector<RockFace> &faces, double &diffuse) {
        const std::filesystem::path folder = s_folder / (name + "_out");
        std::filesystem::remove_all(folder);
        Feed air({15.0}), sky({300.0});
        auto component = configured(
            valley(name, eastWall, 20.0), writeTargets("center", kCenter),
            "2001-09-22 08:00", "2001-09-22 08:30",
            {{"search_distance", {{"values", {150.0}}}},
             {"rock_conductivity", {{"values", {0.0}}}},
             {"terrain_reflection", {{"values", {reflection}}}},
             {"output_folder", {{"values", {folder.string()}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {300.0, 300.0}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "longwave_above", sky);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        for (int i = 0; i < 30; ++i)
            component->update();
        EXPECT_LT(value(*component, "solar_elevation"), 30.0);
        EXPECT_GT(value(*component, "solar_elevation"), 15.0);
        faces = rockFaces(folder);
        diffuse = value(*component, "shortwave_diffuse") /
                  value(*component, "sky_view_factor");
        return value(*component, "terrain_temperature") + kKelvin;
    };
    std::vector<RockFace> faces, open;
    double diffuse = 0.0, unused = 0.0;
    const double hidden =
        run("valley_60_20", 60.0, "uniform", faces, diffuse);
    const double sunny = run("valley_5_20", 5.0, "uniform", open, unused);

    std::vector<double> sun;
    for (const RockFace &face : faces)
        sun.push_back(0.8 * (diffuse * face.sky +
                             0.2 * 300.0 * (1.0 - face.sky)));
    const std::vector<double> rock =
        balanced(faces, sun, 300.0, 15.0 + kKelvin, 5.7, 0.92);
    EXPECT_NEAR(hidden, std::pow(glowOf(faces, rock) / kStefan, 0.25), 0.1);
    EXPECT_GT(sunny, hidden + 5.0);

    // With the light that rock in the shade really reflects, the rock is
    // cooler: it takes up 0.8 of the sky's light and of what is bounced.
    const double lit =
        run("valley_60_20", 60.0, "lit_rock", faces, diffuse);
    std::vector<double> sky;
    for (const RockFace &face : faces)
        sky.push_back(diffuse * face.sky);
    std::vector<double> taken = bounced(faces, sky);
    for (double &watts : taken)
        watts *= 0.8;
    const std::vector<double> cooler =
        balanced(faces, taken, 300.0, 15.0 + kKelvin, 5.7, 0.92);
    EXPECT_NEAR(lit, std::pow(glowOf(faces, cooler) / kStefan, 0.25), 0.1);
    EXPECT_LT(lit, hidden - 0.5);
}

TEST_F(TerrainRadiationTest, TheHeatTheRockPassesToTheAirCanBeSet)
{
    // The slope at night in a wind of 3 m/s: it settles between the air's
    // temperature and the cold sky's, the closer to the air the more heat
    // it exchanges with it.
    const auto run = [&](double still, double withWind) {
        const std::filesystem::path folder = s_folder / "rock_exchange_out";
        std::filesystem::remove_all(folder);
        Feed air({20.0}), sky({300.0}), wind({3.0});
        auto component = configured(
            southSlope("slope_25", 25.0), writeTargets("center", kCenter),
            "2001-09-22 00:00", "2001-09-22 00:30",
            {{"search_distance", {{"values", {150.0}}}},
             {"rock_conductivity", {{"values", {0.0}}}},
             {"rock_air_exchange", {{"values", {still}}}},
             {"rock_wind_exchange", {{"values", {withWind}}}},
             {"output_folder", {{"values", {folder.string()}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "longwave_above", sky);
        connect(*component, "wind_speed", wind);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        for (int i = 0; i < 30; ++i)
            component->update();
        const std::vector<double> rock =
            balanced(rockFaces(folder), {0.0}, 300.0, 20.0 + kKelvin,
                     still + withWind * 3.0, 0.92);
        const double found =
            value(*component, "terrain_temperature") + kKelvin;
        EXPECT_NEAR(found, rock.at(0), 0.02) << still << ' ' << withWind;
        return found;
    };
    const double brisk = run(11.8, 4.2);
    const double same = run(8.0, 0.0);
    const double none = run(0.0, 0.0);
    EXPECT_GT(brisk, same + 2.0);
    EXPECT_GT(same, none + 2.0);
}

TEST_F(TerrainRadiationTest, HeatGoesIntoTheRockAsADailyWave)
{
    // Air that swings 10 degC about 20 degC once a day, rock that neither
    // takes up nor sends out radiation: the surface follows the air through
    // 5.7 W/m2/K against the rock's own k (1 + i) / d, with
    // d = sqrt(2 k / (rho c omega)) the depth the daily wave reaches. Six
    // days in steps of 15 minutes; the last day is compared.
    const double conductivity = 2.5, density = 2500.0, capacity = 800.0;
    const double omega = 2.0 * std::numbers::pi / 86400.0;
    const double depth =
        std::sqrt(2.0 * conductivity / (density * capacity * omega));
    const std::complex<double> response =
        5.7 / (5.7 + conductivity * std::complex<double>(1.0, 1.0) / depth);
    EXPECT_NEAR(std::abs(response), 0.2431, 0.0001);
    EXPECT_NEAR(-std::arg(response) / kRadian, 35.10, 0.01);

    Feed air({20.0}), sky({300.0});
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-10 00:00", "2001-09-16 00:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"time_step", {{"values", {900.0}}}},
         {"time_substep", {{"values", {900.0}}}},
         {"rock_emissivity", {{"values", {0.0}}}},
         {"shortwave_above_series",
          {{"times", {2452162.5, 2452169.5}}, {"values", {0.0, 0.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "terrain_temperature"), 20.0, 1e-9);
    double inPhase = 0.0, quarterLate = 0.0;
    for (int step = 1; step <= 576; ++step)
    {
        const double phase = omega * step * 900.0;
        air.set({20.0 + 10.0 * std::sin(phase)});
        component->update();
        if (step > 480)
        {
            const double rock = value(*component, "terrain_temperature");
            inPhase += 2.0 * rock * std::sin(phase) / 96.0;
            quarterLate += 2.0 * rock * std::cos(phase) / 96.0;
        }
    }
    EXPECT_EQ(component->status(), Status::Done);
    EXPECT_NEAR(std::hypot(inPhase, quarterLate),
                10.0 * std::abs(response), 0.03);
    EXPECT_NEAR(std::atan2(-quarterLate, inPhase) / kRadian,
                -std::arg(response) / kRadian, 1.5);
}

TEST_F(TerrainRadiationTest, AGapInTheWeatherLeavesTheRockAsItWas)
{
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 00:00", "2001-09-22 00:03",
        {{"search_distance", {{"values", {150.0}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    component->update();
    const double before = value(*component, "terrain_temperature");
    EXPECT_LT(before, 20.0);
    sky.set({std::nan("")});
    component->update();
    EXPECT_TRUE(std::isnan(value(*component, "terrain_temperature")));
    EXPECT_TRUE(std::isnan(value(*component, "longwave_incident")));
    sky.set({300.0});
    component->update();
    const double after = value(*component, "terrain_temperature");
    EXPECT_LT(after, before);
    EXPECT_GT(after, before - 0.2);
}

// ── Time, files and the map ───────────────────────────────────────────────

TEST_F(TerrainRadiationTest, TheRunStepsFromStartToEndAndWritesEveryTime)
{
    const std::filesystem::path folder = s_folder / "steps_out";
    std::filesystem::remove_all(folder);
    auto component = configured(
        level(), writeTargets("two", "id,x,y\nA,150,200\nB,250,200\n"),
        "09/22/2001 11:00", "09/22/2001 12:00",
        {{"time_step", {{"values", {900.0}}}},
         {"time_substep", {{"values", {300.0}}}},
         {"output_folder", {{"values", {folder.string()}}}}});
    auto *timed =
        dynamic_cast<HydroCouple::Temporal::ITimeModelComponent *>(
            component.get());
    ASSERT_NE(timed, nullptr);
    ASSERT_TRUE(component->validate().empty());
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const double start = timed->currentDateTime()->julianDay();
    EXPECT_NEAR(start, 2452174.5 + 11.0 / 24.0, 1e-9);
    EXPECT_NEAR(timed->nextDateTimeJulianDay(), start + 900.0 / 86400.0,
                1e-9);
    EXPECT_NEAR(timed->simulationPeriod()->duration(), 1.0 / 24.0, 1e-9);

    int updates = 0;
    while (component->status() != Status::Done &&
           component->status() != Status::Failed && updates < 100)
    {
        component->update();
        ++updates;
    }
    EXPECT_EQ(component->status(), Status::Done);
    EXPECT_EQ(updates, 4);
    EXPECT_NEAR(timed->currentDateTime()->julianDay(), start + 1.0 / 24.0,
                1e-9);
    EXPECT_NEAR(timed->nextDateTimeJulianDay(), start + 1.0 / 24.0, 1e-9);
    component->finish();
    EXPECT_EQ(component->status(), Status::Finished);

    const std::vector<std::string> shade = lines(folder / "shade_factor.csv");
    ASSERT_EQ(shade.size(), 6u);
    EXPECT_EQ(shade[0], "Datetime,A,B");
    EXPECT_EQ(shade[1], "09/22/2001 11:00:00,0,0");
    EXPECT_EQ(shade[2], "09/22/2001 11:15:00,0,0");
    EXPECT_EQ(shade[5], "09/22/2001 12:00:00,0,0");
    EXPECT_EQ(lines(folder / "shortwave_factor.csv").size(), 6u);
    EXPECT_EQ(lines(folder / "solar_elevation.csv").size(), 6u);
    // No measured shortwave: no shortwave tables.
    EXPECT_FALSE(std::filesystem::exists(folder / "shortwave_incident.csv"));
}

TEST_F(TerrainRadiationTest, MapCoordinatesGiveEachTargetItsOwnPlaceAndSun)
{
    // Latitude, longitude and grid convergence from pyproj for EPSG:26912.
    const std::string terrain = writeTerrain(
        "utm", 100, 10.0, [](double, double) { return 1000.0; }, 446500.0,
        4077500.0, kUtm12);
    const std::filesystem::path folder = s_folder / "utm_out";
    auto component = configured(
        terrain, writeTargets("utm", "id,x,y\nA,447000,4078000\n"),
        "2001-06-21 16:45", "2001-06-21 16:45",
        {{"search_distance", {{"values", {100.0}}}},
         {"output_folder", {{"values", {folder.string()}}}}},
        std::nan(""), std::nan(""));
    ASSERT_EQ(component->status(), Status::Initialized);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> table = lines(folder / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    std::stringstream row(table[1]);
    std::string field;
    std::vector<std::string> fields;
    while (std::getline(row, field, ','))
        fields.push_back(field);
    ASSERT_EQ(fields.size(), 7u);
    EXPECT_NEAR(std::stod(fields[2]), 36.846416887, 2e-8);
    EXPECT_NEAR(std::stod(fields[3]), -111.594469268, 2e-8);
    EXPECT_NEAR(std::stod(fields[4]), -0.356495, 1e-5);
    // pvlib at that place and time: 33.9299 and 275.4446.
    EXPECT_NEAR(value(*component, "solar_elevation"), 33.9299, 0.02);
    EXPECT_NEAR(value(*component, "solar_azimuth"), 275.4446, 0.02);
}

TEST_F(TerrainRadiationTest, GridNorthIsTurnedToTrueNorthForTheShadow)
{
    // Far west of the central meridian grid north points 1.455 degrees
    // west of true north (pyproj). At 07:30 on 22 September 2001 the sun
    // here is 12.895 degrees high at true azimuth 99.281 (pvlib), which is
    // 100.736 from grid north. The valley runs along grid east with a
    // south wall of 52.8 degrees. Seen 10.736 degrees off the valley's
    // line the wall reaches 13.8 degrees and shades the target; seen
    // 9.281 degrees off it, as without the turn, it would reach only 12.0.
    const std::string terrain = writeTerrain(
        "utm_valley", 400, 1.0,
        [](double, double y) {
            return 1000.0 +
                   std::max(0.0, 3950000.0 - y) * std::tan(52.8 * kRadian);
        },
        274020.0, 3949800.0, kUtm12);
    auto component = configured(
        terrain, writeTargets("utm_valley", "id,x,y\nA,274220,3950000\n"),
        "2001-09-22 07:30", "2001-09-22 07:30",
        {{"search_distance", {{"values", {150.0}}}}}, std::nan(""),
        std::nan(""));
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_NEAR(value(*component, "solar_elevation"), 12.895, 0.02);
    EXPECT_NEAR(value(*component, "solar_azimuth"), 99.281, 0.02);
    EXPECT_DOUBLE_EQ(value(*component, "shade_factor"), 1.0);
}

// ── The consumer's own mesh ───────────────────────────────────────────────

TEST_F(TerrainRadiationTest, AMeshGivesOneValuePerFaceInItsOrder)
{
    // Small faces are sampled at their centroids, so they get what point
    // targets there get. The long face, 60 m by 40 m, is sampled at 3 by 2
    // points when they stand 20 m apart.
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    const std::string mesh = writeMesh("three_faces", threeFaces());
    const std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {150.0}}}},
        {"sample_spacing", {{"values", {20.0}}}}};
    auto faces = onMesh(terrain, mesh, "2001-09-22 08:00", "2001-09-22 08:00",
                        more);
    ASSERT_EQ(faces->status(), Status::Initialized);
    faces->prepare();
    ASSERT_EQ(faces->status(), Status::Updated);
    auto points = configured(
        terrain,
        writeTargets("three_faces",
                     "id,x,y\nT,234,204\nS,200,200\n"
                     "1,130,190\n2,150,190\n3,170,190\n"
                     "4,130,210\n5,150,210\n6,170,210\n"),
        "2001-09-22 08:00", "2001-09-22 08:00", more);
    points->prepare();
    ASSERT_EQ(points->status(), Status::Updated);
    for (const char *id : {"sky_view_factor", "direct_factor"})
    {
        const std::vector<double> face = values(*faces, id);
        const std::vector<double> point = values(*points, id);
        ASSERT_EQ(face.size(), 3u);
        ASSERT_EQ(point.size(), 8u);
        EXPECT_NEAR(face[0], point[0], 1e-12) << id;
        EXPECT_NEAR(face[1], point[1], 1e-12) << id;
        double mean = 0.0;
        for (size_t i = 2; i < 8; ++i)
            mean += point[i] / 6.0;
        EXPECT_NEAR(face[2], mean, 1e-12) << id;
    }
    // The three faces differ, so an exchanged order would show.
    const std::vector<double> sky = values(*faces, "sky_view_factor");
    EXPECT_GT(std::abs(sky[0] - sky[1]), 0.01);
    EXPECT_GT(std::abs(sky[1] - sky[2]), 0.01);

    // A consumer and a host see which mesh the values are on.
    IOutput *output = outputOf(*faces, "shortwave_factor");
    auto *surface = dynamic_cast<
        HydroCouple::Spatial::IPolyhedralSurfaceComponentDataItem *>(output);
    ASSERT_NE(surface, nullptr);
    EXPECT_EQ(surface->location(), HydroCouple::Spatial::MeshLocation::Face);
    ASSERT_NE(surface->polyhedralSurface(), nullptr);
    EXPECT_EQ(surface->polyhedralSurface()->meshView()->faceCount(), 3);
    EXPECT_EQ(surface->entityDimension(), output->dimensions().at(0));
    auto *named = dynamic_cast<IIdBasedComponentDataItem *>(output);
    ASSERT_NE(named, nullptr);
    EXPECT_EQ(named->identifiers(),
              (std::vector<std::string>{"0", "1", "2"}));
}

TEST_F(TerrainRadiationTest, AFaceIsSampledOnlyInside)
{
    // A triangle whose box reaches over the valley's floor: with samples
    // 20 m apart, 3 of the box's 4 points lie in it.
    SDK::IO::MeshDefinition mesh;
    mesh.meshName = "corner";
    mesh.nodeX = {150.0, 190.0, 150.0};
    mesh.nodeY = {180.0, 180.0, 230.0};
    mesh.faceNodeOffsets = {0, 3};
    mesh.faceNodes = {0, 1, 2};
    const std::filesystem::path folder = s_folder / "corner_out";
    auto component = onMesh(
        valley("valley_40_20", 40.0, 20.0), writeMesh("corner", mesh),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"sample_spacing", {{"values", {20.0}}}},
         {"output_folder", {{"values", {folder.string()}}}}});
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    // The box is 40 by 50 m: 2 by 3 points (50 / 20 rounds up), of which
    // (160, 188.3), (180, 188.3) and (160, 205) lie below the long side.
    const std::vector<std::string> table = lines(folder / "targets.csv");
    ASSERT_EQ(table.size(), 2u);
    EXPECT_EQ(table[1].substr(0, 4), "0,3,");
}

TEST_F(TerrainRadiationTest, APipeAlignmentIsFollowedRoundItsBends)
{
    // The first pipe runs along the valley's floor and turns up its side;
    // straight between its ends it would lie on the slope all the way.
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    const std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {150.0}}}},
        {"sample_spacing", {{"values", {10.0}}}},
        {"edge_width", {{"values", {8.0}}}}};
    auto pipes = onMesh(terrain, writeMesh("two_pipes", twoPipes()),
                        "2001-09-22 08:00", "2001-09-22 08:00", more);
    ASSERT_EQ(pipes->status(), Status::Initialized);
    pipes->prepare();
    ASSERT_EQ(pipes->status(), Status::Updated);
    auto lines = configured(
        terrain,
        writeTargets("two_pipes",
                     "id,x,y,width\nC1,200,100,8\nC1,200,200,8\n"
                     "C1,240,200,8\nC 2,300,200,8\nC 2,240,200,8\n"),
        "2001-09-22 08:00", "2001-09-22 08:00", more);
    lines->prepare();
    ASSERT_EQ(lines->status(), Status::Updated);
    for (const char *id : {"sky_view_factor", "direct_factor"})
        EXPECT_EQ(values(*pipes, id), values(*lines, id)) << id;

    // Without its course and its name an edge is straight and goes by its
    // place.
    SDK::IO::MeshDefinition bare = twoPipes();
    bare.edgeIds.clear();
    bare.edgeLineOffsets.clear();
    bare.edgeLineX.clear();
    bare.edgeLineY.clear();
    auto straight = onMesh(terrain, writeMesh("two_straight_pipes", bare),
                           "2001-09-22 08:00", "2001-09-22 08:00", more);
    straight->prepare();
    auto chord = configured(
        terrain,
        writeTargets("two_straight_pipes",
                     "id,x,y,width\n0,200,100,8\n0,240,200,8\n"
                     "1,300,200,8\n1,240,200,8\n"),
        "2001-09-22 08:00", "2001-09-22 08:00", more);
    chord->prepare();
    EXPECT_EQ(values(*straight, "sky_view_factor"),
              values(*chord, "sky_view_factor"));
    EXPECT_GT(std::abs(values(*straight, "sky_view_factor")[0] -
                       values(*pipes, "sky_view_factor")[0]),
              1e-3);

    // The outputs carry the pipes' names and their lines.
    IOutput *output = outputOf(*pipes, "shortwave_factor");
    auto *named = dynamic_cast<IIdBasedComponentDataItem *>(output);
    ASSERT_NE(named, nullptr);
    EXPECT_EQ(named->identifiers(), (std::vector<std::string>{"C1", "C 2"}));
    EXPECT_EQ(dynamic_cast<IIdBasedComponentDataItem *>(
                  outputOf(*straight, "shortwave_factor"))
                  ->identifiers(),
              (std::vector<std::string>{"0", "1"}));
    auto *geometry =
        dynamic_cast<HydroCouple::Spatial::IGeometryComponentDataItem *>(
            output);
    ASSERT_NE(geometry, nullptr);
    EXPECT_EQ(geometry->geometryType(),
              HydroCouple::Spatial::IGeometry::GeometryType::LineString);
    ASSERT_EQ(geometry->geometryCount(), 2);
    auto *line = dynamic_cast<HydroCouple::Spatial::ILineString *>(
        geometry->geometry(0));
    ASSERT_NE(line, nullptr);
    ASSERT_EQ(line->pointCount(), 3);
    EXPECT_DOUBLE_EQ(line->point(1)->x(), 200.0);
    EXPECT_DOUBLE_EQ(line->point(1)->y(), 200.0);
    line = dynamic_cast<HydroCouple::Spatial::ILineString *>(
        geometry->geometry(1));
    ASSERT_NE(line, nullptr);
    EXPECT_DOUBLE_EQ(line->point(0)->x(), 300.0);
    EXPECT_DOUBLE_EQ(geometry->envelope()->minY(), 100.0);
    EXPECT_DOUBLE_EQ(geometry->envelope()->maxX(), 300.0);
    EXPECT_EQ(geometry->geometryDimension(), output->dimensions().at(0));
}

TEST_F(TerrainRadiationTest, TheEyeStandsOnTheWaterOfALayeredMesh)
{
    // The lake's surface is 20 m above the valley's floor over the square
    // face; its bed and its nodes' heights are far below. The same height
    // as water_level gives the same view from a mesh without layers.
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    const std::filesystem::path path = s_folder / "layered.nc";
    {
        SDK::IO::NetCDFUGRIDWriter writer(path, threeFaces());
        writer.setVerticalCoordinate({0.0, -0.25, -1.0}, {30.0, 31.0, 32.0},
                                     {40.0, 20.0, 40.0});
        ASSERT_EQ(writer.initialize(), 0) << writer.errorMessage();
        writer.finalize();
    }
    const std::string written = (s_folder / "layered_out.nc").string();
    std::filesystem::remove(written);
    std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {150.0}}}}};
    more["output_file"] = {{"values", {written}}};
    auto layered = onMesh(terrain, path.string(), "2001-09-22 12:00",
                          "2001-09-22 12:00", more);
    layered->prepare();
    ASSERT_EQ(layered->status(), Status::Updated);
    more.erase("output_file");
    auto dry = onMesh(terrain, writeMesh("three_faces", threeFaces()),
                      "2001-09-22 12:00", "2001-09-22 12:00", more);
    dry->prepare();
    more["water_level"] = {{"values", {20.0}}};
    auto wet = onMesh(terrain, writeMesh("three_faces", threeFaces()),
                      "2001-09-22 12:00", "2001-09-22 12:00", more);
    wet->prepare();
    const double sky = values(*layered, "sky_view_factor")[1];
    EXPECT_DOUBLE_EQ(sky, values(*wet, "sky_view_factor")[1]);
    EXPECT_GT(sky, values(*dry, "sky_view_factor")[1] + 0.02);
    // The first face lies above that level: its ground wins.
    EXPECT_DOUBLE_EQ(values(*wet, "sky_view_factor")[0],
                     values(*dry, "sky_view_factor")[0]);

    // The file written on it has the same layers.
    layered->finish();
    SDK::IO::VerticalCoordinate vertical;
    std::string message;
    ASSERT_TRUE(SDK::IO::readVerticalCoordinate(written, "lake", 0, vertical,
                                                message))
        << message;
    EXPECT_EQ(vertical.interfaceSigma,
              (std::vector<double>{0.0, -0.25, -1.0}));
    EXPECT_EQ(vertical.depth, (std::vector<double>{30.0, 31.0, 32.0}));
    EXPECT_EQ(vertical.surface, (std::vector<double>{40.0, 20.0, 40.0}));
}

TEST_F(TerrainRadiationTest, AMeshPackageGivesNamesAndWaterDepths)
{
    // The bed of the square face lies at -5 m and its water is 25 m deep:
    // the eye is at 20 m, as with water_level 20.
    SDK::IO::MeshPackage package;
    package.mesh = threeFaces();
    package.mesh.nodeZ.assign(11, -5.0);
    package.horizontalCrs = "LOCAL";
    package.verticalDatum = "LOCAL";
    package.elevationKind = "bed-elevation";
    for (int i = 0; i < 11; ++i)
        package.nodeIds.push_back("n" + std::to_string(i));
    package.faceIds = {"t7", "q1", "q2"};
    package.regionTags.assign(3, "");
    package.initialDepth = {5.0, 25.0, 5.0};
    const std::filesystem::path manifest = s_folder / "package.mesh.json";
    for (const auto &entry : std::filesystem::directory_iterator(s_folder))
        if (entry.path().filename().string().starts_with("package.mesh"))
            std::filesystem::remove(entry.path());
    std::string message;
    ASSERT_TRUE(SDK::IO::writeMeshPackage(manifest, package, message))
        << message;
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {150.0}}}}};
    auto packed = onMesh(terrain, manifest.string(), "2001-09-22 12:00",
                         "2001-09-22 12:00", more);
    packed->prepare();
    ASSERT_EQ(packed->status(), Status::Updated);
    more["water_level"] = {{"values", {20.0}}};
    auto wet = onMesh(terrain, writeMesh("three_faces", threeFaces()),
                      "2001-09-22 12:00", "2001-09-22 12:00", more);
    wet->prepare();
    EXPECT_NEAR(values(*packed, "sky_view_factor")[1],
                values(*wet, "sky_view_factor")[1], 1e-12);
    EXPECT_EQ(dynamic_cast<IIdBasedComponentDataItem *>(
                  outputOf(*packed, "shade_factor"))
                  ->identifiers(),
              package.faceIds);
}

TEST_F(TerrainRadiationTest, TheHeightsOfALineLiftTheEye)
{
    // A river's course with its water 20 m above the valley's floor, given
    // along the course or, for a straight reach, at the nodes.
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    const std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {150.0}}}}};
    SDK::IO::MeshDefinition river;
    river.meshName = "river";
    river.nodeX = {200.0, 200.0};
    river.nodeY = {180.0, 220.0};
    river.edgeNodes = {{0, 1}};
    auto sky = [&](const std::string &name) {
        auto component = onMesh(terrain, writeMesh(name, river),
                                "2001-09-22 12:00", "2001-09-22 12:00", more);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        return value(*component, "sky_view_factor");
    };
    const double dry = sky("river_dry");
    river.nodeZ = {20.0, 20.0};
    const double nodes = sky("river_nodes");
    river.nodeZ.clear();
    river.edgeLineOffsets = {0, 2};
    river.edgeLineX = river.nodeX;
    river.edgeLineY = river.nodeY;
    river.edgeLineZ = {20.0, 20.0};
    const double course = sky("river_course");
    EXPECT_GT(nodes, dry + 0.02);
    EXPECT_DOUBLE_EQ(course, nodes);
}

TEST_F(TerrainRadiationTest, AWholePeriodIsWrittenOnTheSameMesh)
{
    const std::string terrain = valley("valley_40_20", 40.0, 20.0);
    const std::string written = (s_folder / "period" / "faces_out.nc").string();
    std::filesystem::remove(written);
    Feed air({20.0}), sky({300.0});
    auto component = onMesh(
        terrain, writeMesh("three_faces", threeFaces()), "2001-09-22 07:00",
        "2001-09-22 09:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"time_step", {{"values", {1800.0}}}},
         {"time_substep", {{"values", {600.0}}}},
         {"output_file", {{"values", {written}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {500.0, 500.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    const std::vector<std::string> ids = {
        "sky_view_factor",     "shade_factor",       "shortwave_factor",
        "shortwave_incident",  "longwave_incident",  "terrain_temperature",
        "solar_azimuth"};
    std::map<std::string, std::vector<double>> expected;
    auto keep = [&] {
        for (const std::string &id : ids)
            for (double value : values(*component, id))
                expected[id].push_back(value);
    };
    keep();
    while (component->status() == Status::Updated)
    {
        component->update();
        keep();
    }
    EXPECT_EQ(component->status(), Status::Done);
    component->finish();

    std::string message;
    SDK::IO::MeshDefinition mesh;
    ASSERT_TRUE(SDK::IO::readUGRIDMesh(written, "", mesh, message)) << message;
    const SDK::IO::MeshDefinition given = threeFaces();
    EXPECT_EQ(mesh.meshName, given.meshName);
    EXPECT_EQ(mesh.nodeX, given.nodeX);
    EXPECT_EQ(mesh.nodeY, given.nodeY);
    EXPECT_EQ(mesh.nodeZ, given.nodeZ);
    EXPECT_EQ(mesh.faceNodeOffsets, given.faceNodeOffsets);
    EXPECT_EQ(mesh.faceNodes, given.faceNodes);
    for (const std::string &id : ids)
    {
        std::vector<double> times;
        EXPECT_EQ(recorded(written, id, 3, times), expected[id]) << id;
        ASSERT_EQ(times.size(), 5u);
        EXPECT_NEAR(times[0], 2452174.5 + 7.0 / 24.0, 1e-9);
        EXPECT_NEAR(times[4], 2452174.5 + 9.0 / 24.0, 1e-9);
    }
    // What the values are, in the words of the CF conventions.
    const std::string bytes = contents(written);
    EXPECT_NE(bytes.find("degree_Celsius"), std::string::npos);
    EXPECT_NE(bytes.find("surface_downwelling_shortwave_flux_in_air"),
              std::string::npos);

    // A finished run has let go of its file: another can replace it while
    // the first still exists.
    auto again = onMesh(terrain, writeMesh("three_faces", threeFaces()),
                        "2001-09-22 07:00", "2001-09-22 07:00",
                        {{"output_file", {{"values", {written}}}}});
    again->prepare();
    EXPECT_EQ(again->status(), Status::Updated);

    // The sun moves over the morning, so the times are not one time five
    // times over.
    EXPECT_GT(expected["solar_azimuth"][12],
              expected["solar_azimuth"].front() + 15.0);
}

TEST_F(TerrainRadiationTest, OnlyTheOutputsAskedForAreWritten)
{
    const std::string written = (s_folder / "asked_out.nc").string();
    const std::filesystem::path folder = s_folder / "asked_out";
    std::filesystem::remove(written);
    std::filesystem::remove_all(folder);
    const std::string mesh = writeMesh("two_pipes", twoPipes());
    auto run = [&](const std::string &fields) {
        auto component = onMesh(
            level(), mesh, "2001-09-22 12:00", "2001-09-22 12:00",
            {{"output_file", {{"values", {written}}}},
             {"output_folder", {{"values", {folder.string()}}}},
             {"output_fields", {{"values", {fields}}}}});
        component->prepare();
        const Status status = component->status();
        component->finish();
        return status;
    };
    ASSERT_EQ(run("shade_factor, sky_view_factor"), Status::Updated);
    std::vector<double> times;
    EXPECT_EQ(recorded(written, "sky_view_factor", 2, times),
              (std::vector<double>{1.0, 1.0}));
    EXPECT_EQ(recorded(written, "shade_factor", 2, times),
              (std::vector<double>{0.0, 0.0}));
    EXPECT_TRUE(std::filesystem::exists(folder / "sky_view_factor.csv"));
    EXPECT_FALSE(std::filesystem::exists(folder / "solar_azimuth.csv"));
    std::string message;
    // The pipes keep their names and their bends.
    SDK::IO::MeshDefinition pipes;
    ASSERT_TRUE(SDK::IO::readUGRIDMesh(written, "", pipes, message));
    EXPECT_EQ(pipes.edgeNodes, twoPipes().edgeNodes);
    EXPECT_EQ(pipes.edgeIds, twoPipes().edgeIds);
    EXPECT_EQ(pipes.edgeLineX, twoPipes().edgeLineX);

    // A name that is no output, and one without values in this run.
    EXPECT_EQ(run("shade_factor,shade"), Status::Failed);
    EXPECT_EQ(run("shortwave_incident"), Status::Failed);
}

TEST_F(TerrainRadiationTest, LinesOfATableAreWrittenAsANetwork)
{
    const std::string written = (s_folder / "table_out.nc").string();
    std::filesystem::remove(written);
    const std::map<std::string, nlohmann::json> more = {
        {"output_file", {{"values", {written}}}}};
    auto component = configured(
        level(),
        writeTargets("reach",
                     "id,x,y\nR1,100,200\nR1,150,220\nR1,200,200\n"
                     "R2,200,200\nR2,250,200\n"
                     "R3,200,200\nR3,200,250\n"),
        "2001-09-22 12:00", "2001-09-22 12:00", more);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    component->finish();
    std::string message;
    SDK::IO::MeshDefinition network;
    ASSERT_TRUE(SDK::IO::readUGRIDMesh(written, "", network, message))
        << message;
    // All three meet at 200, 200.
    EXPECT_EQ(network.nodeX,
              (std::vector<double>{100.0, 200.0, 250.0, 200.0}));
    const std::vector<std::array<int64_t, 2>> edges = {
        {0, 1}, {1, 2}, {1, 3}};
    EXPECT_EQ(network.edgeNodes, edges);
    EXPECT_EQ(network.edgeIds, (std::vector<std::string>{"R1", "R2", "R3"}));
    EXPECT_EQ(network.edgeLineOffsets, (std::vector<int64_t>{0, 3, 5, 7}));
    EXPECT_EQ(network.edgeLineY,
              (std::vector<double>{200.0, 220.0, 200.0, 200.0, 200.0, 200.0,
                                   250.0}));
    std::vector<double> times;
    EXPECT_EQ(recorded(written, "sky_view_factor", 3, times),
              (std::vector<double>{1.0, 1.0, 1.0}));

    // A point is no mesh.
    auto point = configured(level(), writeTargets("center", kCenter),
                            "2001-09-22 12:00", "2001-09-22 12:00", more);
    const auto told = std::make_shared<Told>();
    point->connect(told);
    point->prepare();
    EXPECT_EQ(point->status(), Status::Failed);
    EXPECT_NE(told->message.find("is a point"), std::string::npos)
        << told->message;
}

TEST_F(TerrainRadiationTest, AFileOnAMapSaysTheUnitOfItsCoordinates)
{
    auto unitsIn = [&](const std::string &name, const std::string &terrain,
                       double latitude, double longitude) {
        const std::string written = (s_folder / (name + ".nc")).string();
        auto component = configured(
            terrain,
            writeTargets("units", "id,x,y\nR1,447000,4078000\n"
                                  "R1,447040,4078000\n"),
            "2001-09-22 12:00", "2001-09-22 12:00",
            {{"search_distance", {{"values", {100.0}}}},
             {"output_file", {{"values", {written}}}}},
            latitude, longitude);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        component->finish();
        const std::string bytes = contents(written);
        int count = 0;
        for (size_t at = 0;
             (at = bytes.find("units", at)) != std::string::npos; ++at)
            ++count;
        return count;
    };
    auto flat = [](double, double) { return 1000.0; };
    // Easting and northing of the nodes and of the lines' vertices.
    EXPECT_EQ(unitsIn("units_map",
                      writeTerrain("units_map", 100, 10.0, flat, 446500.0,
                                   4077500.0, kUtm12),
                      std::nan(""), std::nan("")),
              unitsIn("units_plain",
                      writeTerrain("units_plain", 100, 10.0, flat, 446500.0,
                                   4077500.0),
                      36.8, -111.6) +
                  4);
}

// ── A supplied terrain ────────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, ASuppliedTerrainActsAsTheSameTerrainInAFile)
{
    auto steps = [](double x, double y) {
        return std::floor(std::abs(x - 150.0) / 4.0) + (y > 350.0 ? 30.0 : 0.0);
    };
    const std::string file = writeTerrain("stairs", 400, 1.0, steps);
    const std::string targets = writeTargets("center", kCenter);
    const std::map<std::string, nlohmann::json> more = {
        {"search_distance", {{"values", {190.0}}}}};
    auto fromFile = configured(file, targets, "2001-09-22 08:00",
                               "2001-09-22 08:00", more);
    fromFile->prepare();
    ASSERT_EQ(fromFile->status(), Status::Updated);

    auto supply = [&](const IComponentDataItem &item, std::string &message) {
        auto component = configured("", targets, "2001-09-22 08:00",
                                    "2001-09-22 08:00", more);
        for (IArgument *argument : component->arguments())
            if (argument->id() == "terrain" &&
                !argument->initialize(item, message))
                return std::unique_ptr<IModelComponent>();
        return component;
    };
    Grid grid(400, steps);
    std::string message;
    auto component = supply(grid, message);
    ASSERT_NE(component, nullptr) << message;
    EXPECT_TRUE(component->validate().empty());
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_LT(value(*component, "sky_view_factor"), 0.99);
    EXPECT_DOUBLE_EQ(value(*component, "sky_view_factor"),
                     value(*fromFile, "sky_view_factor"));
    EXPECT_DOUBLE_EQ(value(*component, "shade_factor"),
                     value(*fromFile, "shade_factor"));

    // A file named afterwards takes over again.
    set(*component, "terrain", {{"values", {level()}}});
    component->initialize();
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    EXPECT_DOUBLE_EQ(value(*component, "sky_view_factor"), 1.0);

    // Its map projection places the sun, as a file's does: the place and
    // the numbers of MapCoordinatesGiveEachTargetItsOwnPlaceAndSun.
    Grid mapped(200, [](double, double) { return 1000.0; });
    mapped.held.west = 446900.0;
    mapped.held.south = 4077900.0;
    SDK::IO::MeshPackage zone;
    zone.horizontalCrs = "EPSG:26912";
    zone.verticalDatum = "LOCAL";
    zone.elevationKind = "terrain-elevation";
    mapped.held.reference =
        std::make_unique<SDK::IO::MeshPackageReference>(zone);
    auto placed = configured(
        "", writeTargets("utm", "id,x,y\nA,447000,4078000\n"),
        "2001-06-21 16:45", "2001-06-21 16:45",
        {{"search_distance", {{"values", {50.0}}}}}, std::nan(""),
        std::nan(""));
    for (IArgument *argument : placed->arguments())
        if (argument->id() == "terrain")
            ASSERT_TRUE(argument->initialize(mapped, message)) << message;
    placed->prepare();
    ASSERT_EQ(placed->status(), Status::Updated);
    EXPECT_NEAR(value(*placed, "solar_elevation"), 33.9299, 0.02);
    EXPECT_NEAR(value(*placed, "solar_azimuth"), 275.4446, 0.02);

    // A cell without a height under the target, a turned raster, colors
    // instead of heights, and an item that holds no raster.
    Grid holed(400, [&](double x, double y) {
        return std::abs(x - 200.0) < 2.0 ? Grid::gap : steps(x, y);
    });
    Grid turned(400, steps);
    turned.held.turn = 0.1;
    Grid colors(400, steps);
    colors.held.band.type =
        HydroCouple::Spatial::IRaster::RasterDataType::ARGB32;
    for (Grid *bad : {&holed, &turned, &colors})
    {
        auto refused = supply(*bad, message);
        ASSERT_NE(refused, nullptr) << message;
        refused->prepare();
        EXPECT_EQ(refused->status(), Status::Failed);
    }
    Feed number({1.0});
    message.clear();
    EXPECT_EQ(supply(number.output, message), nullptr);
    EXPECT_FALSE(message.empty());
}

// ── Rock shared by zones ──────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, TargetsInOneZoneShareTheRockOfTheFirst)
{
    // Four targets on a slope under a cold sky, two in the square from 150
    // to 300, one east and one north of it, each with its own air. In a zone the
    // rock follows the first target's air; each target still sees it
    // through its own share of the view.
    const std::string terrain = southSlope("slope_25", 25.0);
    const std::string targets =
        writeTargets("zones", "id,x,y\nA,180,200\nB,220,200\nC,310,200\n"
                              "D,180,310\n");
    auto run = [&](double zone, const std::string &folder) {
        Feed air({20.0, 35.0, 5.0, 40.0}), sky({300.0});
        auto component = configured(
            terrain, targets, "2001-09-22 00:00", "2001-09-22 00:10",
            {{"search_distance", {{"values", {80.0}}}},
             {"rock_zone_size", {{"values", {zone}}}},
             {"output_folder", {{"values", {(s_folder / folder).string()}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "longwave_above", sky);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        while (component->status() == Status::Updated)
            component->update();
        std::vector<double> result = values(*component, "terrain_temperature");
        for (double value : values(*component, "longwave_terrain"))
            result.push_back(value);
        return result;
    };
    const std::vector<double> alone = run(0.0, "zones_alone");
    const std::vector<double> shared = run(150.0, "zones_shared");
    EXPECT_LT(alone[0], alone[1] - 5.0);
    EXPECT_GT(alone[0], alone[2] + 5.0);
    EXPECT_DOUBLE_EQ(shared[0], alone[0]);
    EXPECT_NEAR(shared[1], shared[0], 1e-9);
    EXPECT_DOUBLE_EQ(shared[2], alone[2]);
    EXPECT_DOUBLE_EQ(shared[3], alone[3]);
    // B sees the slope from the same height as A: the same longwave.
    EXPECT_NEAR(shared[5], shared[4], 1e-3 * shared[4]);
    EXPECT_GT(alone[5], shared[5] + 1.0);
    // Every target's shares still fill what the sky leaves of its view.
    const std::vector<RockFace> faces = rockFaces(s_folder / "zones_shared");
    ASSERT_EQ(faces.size(), 4u);
    EXPECT_EQ(faces[1].aspect, 180);
}

TEST_F(TerrainRadiationTest, ATargetSeesTheSharedRockWithItsOwnShares)
{
    // On the valley's floor and halfway up its west side, 40 m away: each
    // sees both walls, but not the same share of them.
    const std::filesystem::path folder = s_folder / "own_shares";
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        valley("valley_35_20", 35.0, 20.0),
        writeTargets("own_shares", "id,x,y\nA,200,200\nB,160,200\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {150.0}}}},
         {"rock_zone_size", {{"values", {1000.0}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {500.0, 500.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    std::map<std::string, double> shares;
    for (const std::string &row : lines(folder / "rock_faces.csv"))
    {
        std::istringstream fields(row);
        std::string id, skip, share;
        std::getline(fields, id, ',');
        std::getline(fields, skip, ',');
        std::getline(fields, skip, ',');
        std::getline(fields, share, ',');
        if (id != "id")
            shares[id] += std::stod(share);
    }
    const std::vector<double> view = values(*component, "sky_view_factor");
    EXPECT_NEAR(shares["A"], 1.0 - view[0], 1e-9);
    EXPECT_NEAR(shares["B"], 1.0 - view[1], 1e-9);
    EXPECT_GT(std::abs(view[0] - view[1]), 0.005);
}

TEST_F(TerrainRadiationTest, TheRockOfAZoneKnowsNothingOfTheOtherZones)
{
    // C beside a target in much warmer air, each with its own rock, and C
    // by itself: the same rock and the same light, to the last digit.
    const std::string terrain = valley("valley_35_20", 35.0, 20.0);
    const auto run = [&](const std::string &name, const std::string &rows,
                         Feed &air) {
        Feed sky({300.0});
        auto component = configured(
            terrain, writeTargets(name, "id,x,y\n" + rows),
            "2001-09-22 12:00", "2001-09-22 12:10",
            {{"search_distance", {{"values", {150.0}}}},
             {"shortwave_above_series",
              {{"times", {2452174.5, 2452175.5}},
               {"values", {500.0, 500.0}}}}});
        connect(*component, "air_temperature", air);
        connect(*component, "longwave_above", sky);
        component->prepare();
        EXPECT_EQ(component->status(), Status::Updated);
        while (component->status() == Status::Updated)
            component->update();
        return std::pair(values(*component, "terrain_temperature").back(),
                         values(*component, "shortwave_reflected").back());
    };
    Feed both({40.0, 5.0}), one({5.0});
    const auto beside = run("two_zones", "A,250,200\nC,200,200\n", both);
    const auto alone = run("one_zone", "C,200,200\n", one);
    EXPECT_DOUBLE_EQ(beside.first, alone.first);
    EXPECT_DOUBLE_EQ(beside.second, alone.second);
}

TEST_F(TerrainRadiationTest, AZoneWhoseFirstTargetSeesNoRockStillWarmsIt)
{
    // A on a round hill sees nothing above its horizon; B at the foot sees
    // the hill. In one zone B's rock takes A's weather and must still have
    // a temperature; A's own view is all sky.
    const std::string terrain =
        writeTerrain("hill", 400, 1.0, [](double x, double y) {
            return std::max(0.0, 40.0 - 0.5 * std::hypot(x - 150.0, y - 200.0));
        });
    Feed air({20.0}), sky({300.0});
    auto component = configured(
        terrain, writeTargets("hilltop", "id,x,y\nA,150,200\nB,240,200\n"),
        "2001-09-22 00:00", "2001-09-22 00:02",
        {{"search_distance", {{"values", {120.0}}}},
         {"rock_zone_size", {{"values", {1000.0}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    ASSERT_EQ(component->status(), Status::Updated);
    component->update();
    component->update();
    const std::vector<double> view = values(*component, "sky_view_factor");
    ASSERT_DOUBLE_EQ(view[0], 1.0);
    ASSERT_LT(view[1], 0.99);
    const std::vector<double> rock = values(*component, "terrain_temperature");
    EXPECT_LT(rock[1], 20.0);
    EXPECT_GT(rock[1], 15.0);
    const std::vector<double> longwave =
        values(*component, "longwave_incident");
    EXPECT_NEAR(longwave[0], 300.0, 1e-9);
    EXPECT_GT(longwave[1], 300.0);

    // By day the hill reflects light to B, and B's view says how much of it
    // the hill's own faces see of each other.
    const std::filesystem::path folder = s_folder / "hilltop_out";
    std::filesystem::remove_all(folder);
    auto day = configured(
        terrain, writeTargets("hilltop", "id,x,y\nA,150,200\nB,240,200\n"),
        "2001-09-22 12:00", "2001-09-22 12:00",
        {{"search_distance", {{"values", {120.0}}}},
         {"rock_zone_size", {{"values", {1000.0}}}},
         {"terrain_albedo", {{"values", {0.9}}}},
         {"output_folder", {{"values", {folder.string()}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.1, 0.1}}}}});
    day->prepare();
    ASSERT_EQ(day->status(), Status::Updated);
    const std::vector<double> reflected = values(*day, "shortwave_reflected");
    EXPECT_DOUBLE_EQ(reflected[0], 0.0);
    const std::vector<RockFace> faces = rockFaces(folder, "B");
    std::vector<double> light;
    for (const RockFace &face : faces)
        light.push_back(0.1 * face.sky);
    EXPECT_NEAR(reflected[1], reflectedBy(faces, bounced(faces, light)),
                1e-3 * reflected[1]);
}

TEST_F(TerrainRadiationTest, RockWithoutWeatherAtTheStartBeginsWithTheFirst)
{
    Feed air({std::nan("")}), sky({300.0});
    auto component = configured(
        southSlope("slope_25", 25.0), writeTargets("center", kCenter),
        "2001-09-22 00:00", "2001-09-22 00:03",
        {{"search_distance", {{"values", {150.0}}}},
         {"shortwave_above_series",
          {{"times", {2452174.5, 2452175.5}}, {"values", {0.0, 0.0}}}}});
    connect(*component, "air_temperature", air);
    connect(*component, "longwave_above", sky);
    component->prepare();
    EXPECT_TRUE(std::isnan(value(*component, "terrain_temperature")));
    component->update();
    EXPECT_TRUE(std::isnan(value(*component, "terrain_temperature")));
    air.set({20.0});
    component->update();
    EXPECT_NEAR(value(*component, "terrain_temperature"), 20.0, 1e-9);
    component->update();
    EXPECT_LT(value(*component, "terrain_temperature"), 20.0);
    EXPECT_GT(value(*component, "terrain_temperature"), 15.0);

    // Prepared again, the rock starts again.
    air.set({30.0});
    component->prepare();
    EXPECT_NEAR(value(*component, "terrain_temperature"), 30.0, 1e-9);
}

// ── Refusals ──────────────────────────────────────────────────────────────

TEST_F(TerrainRadiationTest, MeshesThatCannotBeTargetsAreRefused)
{
    const std::string mesh = writeMesh("two_pipes", twoPipes());
    // Both a mesh and a table.
    auto both = onMesh(level(), mesh, "2001-09-22 12:00", "2001-09-22 12:00",
                       {{"targets", {{"values", {writeTargets("center",
                                                              kCenter)}}}}});
    EXPECT_EQ(both->status(), Status::Failed);
    // Two pipes of one name, and nodes alone.
    SDK::IO::MeshDefinition twins = twoPipes();
    twins.edgeIds = {"C1", "C1"};
    SDK::IO::MeshDefinition cloud;
    cloud.meshName = "cloud";
    cloud.nodeX = {200.0};
    cloud.nodeY = {200.0};
    for (const std::string &bad :
         {writeMesh("twins", twins), writeMesh("cloud", cloud)})
        EXPECT_EQ(onMesh(level(), bad, "2001-09-22 12:00", "2001-09-22 12:00")
                      ->status(),
                  Status::Failed)
            << bad;
    // The clock is asked for with a mesh too.
    EXPECT_EQ(onMesh(level(), mesh, "2001-09-22 12:00", "2001-09-22 12:00",
                     {{"utc_offset", {{"values", {99.0}}}}})
                  ->status(),
              Status::Failed);
    // A folder stands where the file should go.
    std::filesystem::create_directories(s_folder / "a_folder.nc");
    auto blocked = onMesh(
        level(), mesh, "2001-09-22 12:00", "2001-09-22 12:00",
        {{"output_file", {{"values", {(s_folder / "a_folder.nc").string()}}}}});
    blocked->prepare();
    EXPECT_EQ(blocked->status(), Status::Failed);
}

TEST_F(TerrainRadiationTest, AnInstanceWithoutTargetsShowsItsPortsAndIsInvalid)
{
    auto component = create();
    EXPECT_EQ(component->outputs().size(), 15u);
    EXPECT_EQ(component->inputs().size(), 7u);
    const std::vector<std::string> problems = component->validate();
    EXPECT_EQ(component->status(), Status::Invalid);
    ASSERT_EQ(problems.size(), 2u);
    EXPECT_EQ(problems[0], "No targets: set the mesh or the targets argument");
    EXPECT_EQ(problems[1], "No terrain: set the terrain argument");
}

TEST_F(TerrainRadiationTest, ATargetOffTheTerrainFailsThePreparation)
{
    auto component = configured(
        level(), writeTargets("off", "id,x,y\nA,200,200\nB,900,200\n"),
        "2001-09-22 12:00", "2001-09-22 12:00");
    component->prepare();
    EXPECT_EQ(component->status(), Status::Failed);
}

TEST_F(TerrainRadiationTest, ATerrainWithoutAMapNeedsALatitudeAndLongitude)
{
    auto component =
        configured(level(), writeTargets("center", kCenter),
                   "2001-09-22 12:00", "2001-09-22 12:00", {}, std::nan(""),
                   std::nan(""));
    ASSERT_EQ(component->status(), Status::Initialized);
    component->prepare();
    EXPECT_EQ(component->status(), Status::Failed);
}

TEST_F(TerrainRadiationTest, BadArgumentsAreRefused)
{
    const std::string terrain = level();
    const std::string targets = writeTargets("center", kCenter);
    const std::map<std::string, nlohmann::json> bad[] = {
        {{"time_step", {{"values", {0.0}}}}},
        {{"time_substep", {{"values", {-1.0}}}}},
        {{"sample_spacing", {{"values", {0.0}}}}},
        {{"cross_samples", {{"values", {0}}}}},
        {{"azimuth_count", {{"values", {3}}}}},
        {{"search_distance", {{"values", {0.0}}}}},
        {{"terrain_albedo", {{"values", {1.5}}}}},
        {{"terrain_reflection", {{"values", {"some"}}}}},
        {{"terrain_reflection", {{"values", {"uniform"}}}},
         {"terrain_albedo_map", {{"values", {terrain}}}}},
        {{"sky_longwave_model", {{"values", {"other"}}}}},
        {{"sky_emissivity_coefficient", {{"values", {0.0}}}}},
        {{"rock_air_exchange", {{"values", {-1.0}}}}},
        {{"rock_wind_exchange", {{"values", {-1.0}}}}},
        {{"rock_air_exchange", {{"values", {0.0}}}},
         {"rock_emissivity", {{"values", {0.0}}}}},
        {{"rock_temperature", {{"values", {"warm"}}}}},
        {{"rock_emissivity", {{"values", {1.2}}}}},
        {{"rock_conductivity", {{"values", {-1.0}}}}},
        {{"rock_density", {{"values", {0.0}}}}},
        {{"rock_heat_capacity", {{"values", {0.0}}}}},
        {{"rock_zone_size", {{"values", {-1.0}}}}},
        {{"edge_width", {{"values", {-1.0}}}}},
        {{"diffuse_model", {{"values", {"other"}}}}},
        {{"diffuse_sky", {{"values", {"other"}}}}},
        {{"utc_offset", {{"values", {15.0}}}}},
        {{"start_time", {{"values", {"yesterday"}}}}},
        {{"end_time", {{"values", {"2001-09-21 12:00"}}}}},
    };
    for (const auto &more : bad)
    {
        auto component = configured(terrain, targets, "2001-09-22 12:00",
                                    "2001-09-22 12:00", more);
        EXPECT_EQ(component->status(), Status::Failed)
            << more.begin()->first;
    }
}

TEST_F(TerrainRadiationTest, MalformedTargetsFilesAreRefused)
{
    const std::string terrain = level();
    const char *const bad[] = {
        "name,x,y\nA,200,200\n",                  // no id column
        "id,x,y\nA,200\n",                        // a short row
        "id,x,y\nA,two,200\n",                    // not a number
        "id,x,y,z\nA,200,200,high\n",             // z not a number
        "id,x,y,width\nA,200,200,-5\n",           // a negative width
        "id,x,y\n,200,200\n",                     // an empty id
        "id,x,y\nA,200,200\nB,210,200\nA,220,200\n", // rows apart
        "id,x,y\n",                               // no targets
    };
    int number = 0;
    for (const char *text : bad)
    {
        auto component = configured(
            terrain, writeTargets("bad_" + std::to_string(number++), text),
            "2001-09-22 12:00", "2001-09-22 12:00");
        EXPECT_EQ(component->status(), Status::Failed) << text;
    }
    auto component = configured(terrain, (s_folder / "absent.csv").string(),
                                "2001-09-22 12:00", "2001-09-22 12:00");
    EXPECT_EQ(component->status(), Status::Failed);
}
