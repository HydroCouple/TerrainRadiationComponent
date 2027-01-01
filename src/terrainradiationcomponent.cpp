// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin

/*!
 * \file   terrainradiationcomponent.cpp
 * \brief  TerrainRadiationComponent — what the terrain does to the sunshine
 *         that reaches a water surface.
 *
 * A river in a canyon, or a lake under cliffs, does not receive the sunshine
 * a weather station on open ground measures: the walls hide the sun for part
 * of the day and hide part of the sky all day. This component works that out
 * from a terrain model. For each target (a consumer's element: a river link,
 * a mesh cell, a lake column) it gives the share of the sky that is open,
 * the share of the direct beam that arrives at each time, and from these the
 * factors that scale a measured, shade-free shortwave series, or the scaled
 * shortwave itself.
 *
 * The method follows Mihalevich et al. (2020, Water Resources Research 56,
 * e2020WR027566): horizon angles in a fan of directions from sample points
 * on the water, the sun's position through the day, and the split of the
 * measured shortwave into a direct and a diffuse part, for which it takes
 * Maxwell's (1987) formula instead of that of Erbs et al. (1982).
 * The component knows no model. It reads the consumer's own mesh or pipe
 * alignment (or a table of points and lines) and the weather, and answers
 * per element, in the order of the mesh.
 *
 * Reading the elements happens while the component initializes, because the
 * outputs have one value per element. Opening the terrain and scanning the
 * horizons, which maps the terrain to the elements, happens once in
 * prepare(): a host initializes a component only to see its ports and must
 * not pay for the scan. Each update() then only moves the sun, the weather
 * and the rock. A run writes its results to a NetCDF file on the mesh it was
 * given, so running the component alone works a whole period out ahead of
 * the models that use it.
 */

#include "hydrocouplesdk/componentabi.h"

#include "hydrocouplesdk/component/abstractmodelcomponent.h"
#include "hydrocouplesdk/component/abstractmodelcomponentinfo.h"
#include "hydrocouplesdk/core/dimension.h"
#include "hydrocouplesdk/core/unit.h"
#include "hydrocouplesdk/core/valuedefinition.h"
#include "hydrocouplesdk/data/argument1d.h"
#include "hydrocouplesdk/data/exchangeitems1d.h"
#include "hydrocouplesdk/data/idbasedexchangeitems.h"
#include "hydrocouplesdk/io/meshpackage.h"
#include "hydrocouplesdk/io/netcdfugridwriter.h"
#include "hydrocouplesdk/io/ugridreader.h"
#include "hydrocouplesdk/io/uriresolver.h"
#include "hydrocouplesdk/spatial/envelopeadapter.h"
#include "hydrocouplesdk/spatial/geometryadapters.h"
#include "hydrocouplesdk/spatial/polyhedralsurfaceargument.h"
#include "hydrocouplesdk/spatial/raster.h"
#include "hydrocouplesdk/temporal/timedata.h"
#include "hydrocouplesdk/version.h"
#include "hydrocouplesdk/temporal/timeseriesargument.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

// The component and its host share the SDK's classes across the plug-in
// boundary, so both must be built with the release CMakeLists.txt names.
static_assert(std::string_view(HYDROCOUPLESDK_VERSION) == TERRAINRADIATION_SDK_VERSION,
              "This is not the HydroCoupleSDK release named in CMakeLists.txt");

using namespace HydroCouple;
using namespace HydroCouple::SDK;

/*!
 * \brief The component and its parts. They are in an unnamed namespace because
 *        the library exports nothing but the entry points a host asks for.
 */
namespace
{

constexpr double kPi = std::numbers::pi;
//! Radians per degree.
constexpr double kRadian = kPi / 180.0;
//! Total solar irradiance at the mean distance of the sun, W/m2.
constexpr double kSolarConstant = 1361.0;
//! Mean radius of the earth, m; the drop of far ground below a level line.
constexpr double kEarthRadius = 6371008.8;
//! Clearness index taken for the direct and diffuse split when no measured
//! shortwave is given: a clear sky.
constexpr double kClearSkyClearness = 0.75;
//! Below this mean sine of the sun's elevation over a time step, all the
//! shortwave counts as diffuse: the clearness index is not defined when the
//! sun is on the horizon.
constexpr double kLowSun = 0.01;
//! Edge length, in cells, of the squares the terrain is read in.
constexpr int kTile = 256;
//! Stefan-Boltzmann constant, W/m2/K4.
constexpr double kStefan = 5.670374419e-8;
//! 0 degC in kelvin.
constexpr double kKelvin = 273.15;
//! The rock a target sees is sorted into faces by the way it looks, in
//! this many compass directions, ...
constexpr int kAspects = 8;
//! ... and by how steep it is, in this many bands of kSlopeBand.
constexpr int kSlopes = 3;
//! Width of a steepness band, radians.
constexpr double kSlopeBand = 30.0 * kRadian;
//! Terrain cells that stand for one rock face when its sun and sky are
//! worked out.
constexpr int kPatches = 3;
//! Directions of the horizon scan from each of those cells.
constexpr int kPatchFan = 72;
//! Layers of the rock a face's heat is conducted through.
constexpr int kRockLayers = 15;
//! Thickness of the layer at the rock's surface, m.
constexpr double kRockFirstLayer = 0.02;
//! Depth of all layers together, m; no heat passes below it.
constexpr double kRockDepth = 10.0;

const double kNaN = std::numeric_limits<double>::quiet_NaN();

// ── Small text helpers ────────────────────────────────────────────────────

/*!
 * \brief Removes leading and trailing spaces, tabs, carriage returns and
 *        line feeds.
 * \param[in] text Any text.
 * \returns The trimmed copy; empty when \p text is only whitespace.
 */
std::string trimmed(const std::string &text)
{
    const auto begin = text.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos)
        return {};
    const auto end = text.find_last_not_of(" \t\r\n");
    return text.substr(begin, end - begin + 1);
}

/*!
 * \brief Reads a whole token as a number.
 * \param[in]  token The token; surrounding whitespace is ignored.
 * \param[out] value The number.
 * \returns true when the trimmed token is not empty and all of it is a
 *          number.
 */
bool parseNumber(const std::string &token, double &value)
{
    const std::string clean = trimmed(token);
    if (clean.empty())
        return false;
    char *end = nullptr;
    value = std::strtod(clean.c_str(), &end);
    return end == clean.c_str() + clean.size();
}

/*!
 * \brief Calendar text to a Julian day.
 *
 * Two spellings: "2001-09-01 06:30[:00]" (a 'T' may stand for the space)
 * and "09/01/2001 06:30[:00]". The time of day is optional. The fields are
 * not range-checked.
 * \param[in]  token     The text; surrounding whitespace is ignored.
 * \param[out] julianDay The time as a Julian day, on the clock of the text.
 * \returns false when neither form gives a year, a month and a day.
 */
bool parseDateTime(const std::string &token, double &julianDay)
{
    const std::string clean = trimmed(token);
    int year = 0, month = 0, day = 0, hour = 0, minute = 0, second = 0;
    char separator = 0;
    if (clean.find('-') == 4 &&
        std::sscanf(clean.c_str(), "%d-%d-%d%c%d:%d:%d", &year, &month, &day,
                    &separator, &hour, &minute, &second) >= 3)
    {
        julianDay = SDK::Temporal::TimeData::gregorianToJulianDay(
            year, month, day, hour, minute, static_cast<double>(second));
        return true;
    }
    hour = minute = second = 0;
    if (std::sscanf(clean.c_str(), "%d/%d/%d %d:%d:%d", &month, &day, &year,
                    &hour, &minute, &second) >= 3)
    {
        julianDay = SDK::Temporal::TimeData::gregorianToJulianDay(
            year, month, day, hour, minute, static_cast<double>(second));
        return true;
    }
    return false;
}

/*!
 * \brief A Julian day as "MM/DD/YYYY HH:MM:SS", rounded to the second.
 * \param[in] julianDay The time.
 * \returns The text, on the clock of \p julianDay.
 */
std::string dateTimeText(double julianDay)
{
    int year = 0, month = 0, day = 0, hour = 0, minute = 0;
    double second = 0.0;
    // Half a second is added so that 05:59:59.9999 is written as 06:00:00.
    SDK::Temporal::TimeData::julianDayToGregorian(julianDay + 0.5 / 86400.0,
                                                  year, month, day, hour,
                                                  minute, second);
    char text[32];
    std::snprintf(text, sizeof text, "%02d/%02d/%04d %02d:%02d:%02d", month,
                  day, year, hour, minute, static_cast<int>(second));
    return text;
}

// ── The sun ───────────────────────────────────────────────────────────────

/*!
 * \brief Where the sun stands, seen from a place on the earth.
 */
struct Sun
{
    double elevation = 0.0; //!< Above the level horizon, radians; no refraction.
    double azimuth   = 0.0; //!< From true north through east, radians, [0, 2 pi).
    double distance  = 1.0; //!< Extraterrestrial irradiance on a surface facing the sun, as a share of the solar constant.
};

/*!
 * \brief The sun's position by the PSA algorithm (Blanco-Muriel, Alarcon-
 *        Padilla, Lopez-Moratalla and Lara-Coira 2001, Solar Energy 70,
 *        431-441).
 *
 * Accurate to about 0.01 degree from 1999 to 2015 and little worse for
 * some decades around. Refraction by the air is left out: it lifts the sun
 * by about half a degree at the horizon and almost nothing above 10 degrees.
 * \param[in] julianDayUtc The time as a Julian day in universal time.
 * \param[in] latitude     North positive, radians.
 * \param[in] longitude    East positive, radians.
 * \returns The elevation, azimuth and distance factor.
 */
Sun sunPosition(double julianDayUtc, double latitude, double longitude)
{
    const double n = julianDayUtc - 2451545.0;
    const double omega = 2.1429 - 0.0010394594 * n;
    const double meanLongitude = 4.8950630 + 0.017202791698 * n;
    const double meanAnomaly = 6.2400600 + 0.0172019699 * n;
    const double eclipticLongitude =
        meanLongitude + 0.03341607 * std::sin(meanAnomaly) +
        0.00034894 * std::sin(2.0 * meanAnomaly) - 0.0001134 -
        0.0000203 * std::sin(omega);
    const double obliquity =
        0.4090928 - 6.2140e-9 * n + 0.0000396 * std::cos(omega);

    double rightAscension =
        std::atan2(std::cos(obliquity) * std::sin(eclipticLongitude),
                   std::cos(eclipticLongitude));
    if (rightAscension < 0.0)
        rightAscension += 2.0 * kPi;
    const double declination =
        std::asin(std::sin(obliquity) * std::sin(eclipticLongitude));

    // A Julian day starts at noon: the hours since midnight are the
    // fraction of the day after adding half a day.
    const double shifted = julianDayUtc + 0.5;
    const double hours = (shifted - std::floor(shifted)) * 24.0;
    const double greenwichSidereal =
        6.6974243242 + 0.0657098283 * n + hours;
    const double hourAngle =
        greenwichSidereal * 15.0 * kRadian + longitude - rightAscension;

    double zenith = std::acos(std::clamp(
        std::cos(latitude) * std::cos(hourAngle) * std::cos(declination) +
            std::sin(declination) * std::sin(latitude),
        -1.0, 1.0));
    double azimuth = std::atan2(-std::sin(hourAngle),
                                std::tan(declination) * std::cos(latitude) -
                                    std::sin(latitude) * std::cos(hourAngle));
    if (azimuth < 0.0)
        azimuth += 2.0 * kPi;
    // Parallax: the observer stands on the surface, not at the center.
    zenith += 6371.01 / 149597890.0 * std::sin(zenith);

    Sun sun;
    sun.elevation = kPi / 2.0 - zenith;
    sun.azimuth = azimuth;
    // The orbit's eccentricity: 1 / r^2 to first order.
    sun.distance = 1.0 + 0.0334 * std::cos(meanAnomaly);
    return sun;
}

/*!
 * \brief The diffuse share of the shortwave on level ground, after Erbs,
 *        Klein and Duffie (1982, Solar Energy 28, 293-302).
 * \param[in] clearness Measured shortwave divided by the shortwave above
 *                      the air on a level surface.
 * \returns The share that is diffuse, 0.165 to 1.
 */
double erbsDiffuseShare(double clearness, double /*sine*/)
{
    if (clearness <= 0.22)
        return 1.0 - 0.09 * clearness;
    if (clearness > 0.80)
        return 0.165;
    return 0.9511 +
           clearness *
               (-0.1604 +
                clearness *
                    (4.388 + clearness * (-16.638 + clearness * 12.336)));
}

/*!
 * \brief The diffuse share of the shortwave on level ground, after the DISC
 *        model of Maxwell (1987, SERI/TR-215-3087).
 *
 * The model gives the direct beam, as a share of the sun's strength above
 * the air, from the clearness index and the length of the beam's path
 * through the air (Kasten 1966), here as in the report without a correction
 * for the height of the place. What the beam leaves is diffuse. Its typical
 * error against stations in dry, high country is smaller than that of Erbs's
 * formula, and smaller without the correction than with it (README.md).
 * \param[in] clearness Measured shortwave divided by the shortwave above
 *                      the air on a level surface.
 * \param[in] sine      Sine of the sun's elevation, above 0.
 * \returns The share that is diffuse, 0 to 1.
 */
double discDiffuseShare(double clearness, double sine)
{
    const double k = std::min(clearness, 1.0);
    const double zenith = std::acos(std::min(sine, 1.0)) / kRadian;
    const double air = std::min(
        1.0 / (sine + 0.15 * std::pow(93.885 - zenith, -1.253)), 12.0);
    double a, b, c;
    if (k <= 0.6)
    {
        a = 0.512 + k * (-1.56 + k * (2.286 - 2.222 * k));
        b = 0.37 + 0.962 * k;
        c = -0.28 + k * (0.932 - 2.048 * k);
    }
    else
    {
        a = -5.743 + k * (21.77 + k * (-27.49 + 11.56 * k));
        b = 41.4 + k * (-118.5 + k * (66.05 + 31.9 * k));
        c = -47.01 + k * (184.2 + k * (-222.0 + 73.81 * k));
    }
    const double clearest =
        0.866 +
        air * (-0.122 + air * (0.0121 + air * (-0.000653 + 1.4e-5 * air)));
    // Below 0 under a dull sky, so that no light at all gives 1.
    const double beam = clearest - (a + b * std::exp(c * air));
    return std::clamp(1.0 - beam / clearness, 0.0, 1.0);
}

//! A formula for the diffuse share of the measured shortwave.
struct DiffuseModel
{
    const char *name; //!< As `diffuse_model` names it.
    //! The share, from the clearness index and the sine of the sun's elevation.
    double (*share)(double clearness, double sine);
};
//! The choices of `diffuse_model`, the default first.
constexpr DiffuseModel kDiffuseModels[] = {{"disc", discDiffuseShare},
                                           {"erbs", erbsDiffuseShare}};

// ── Map coordinates to latitude and longitude ─────────────────────────────

/*!
 * \brief Finds `"<key>",<number>` in well-known text, whatever the case of
 *        the key.
 * \param[in]  wkt   The text.
 * \param[in]  key   The name between the quotes.
 * \param[in]  from  Where to start looking.
 * \param[out] value The number after the comma.
 * \returns Where the match was found, or std::string::npos.
 */
size_t wktNumber(const std::string &wkt, std::string key, size_t from,
                 double &value)
{
    std::string lower = wkt;
    std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
    std::transform(key.begin(), key.end(), key.begin(), ::tolower);
    const size_t at = lower.find("\"" + key + "\",", from);
    if (at == std::string::npos)
        return at;
    value = std::strtod(wkt.c_str() + at + key.size() + 3, nullptr);
    return at;
}

/*!
 * \brief A transverse Mercator projection (UTM and its relatives), read
 *        from a raster's well-known text, turned back into latitude and
 *        longitude.
 *
 * The sun's position needs each target's latitude and longitude, and the
 * horizon scan runs in the terrain's map directions, which differ from true
 * north by the grid convergence. Kruger's series to the third power of the
 * third flattening is used; it is accurate to less than a millimeter
 * within several degrees of the central meridian.
 */
struct TransverseMercator
{
    double semiMajor = 0.0;       //!< Of the ellipsoid, m.
    double inverseFlattening = 0.0;
    double centralMeridian = 0.0; //!< Radians.
    double latitudeOfOrigin = 0.0; //!< Radians.
    double scale = 1.0;
    double falseEasting = 0.0;    //!< Map units.
    double falseNorthing = 0.0;   //!< Map units.
    double unit = 1.0;            //!< Meters per map unit.

    /*!
     * \brief Reads the projection from GDAL's well-known text (WKT 1).
     * \param[in]  wkt     The text of Raster::projectionRef().
     * \param[out] message Why the text was refused.
     * \returns false when the text is empty, is not a transverse Mercator
     *          projection, or lacks the ellipsoid.
     */
    bool read(const std::string &wkt, std::string &message)
    {
        std::string lower = wkt;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        const size_t projection = lower.find("projection[\"transverse_mercator\"");
        if (projection == std::string::npos)
        {
            message = wkt.empty()
                          ? "the terrain has no map projection"
                          : "the terrain's map projection is not transverse "
                            "Mercator (UTM or alike)";
            return false;
        }
        const size_t spheroid = lower.find("spheroid[\"");
        const size_t numbers =
            spheroid == std::string::npos ? spheroid
                                          : lower.find("\",", spheroid + 10);
        if (numbers == std::string::npos ||
            std::sscanf(wkt.c_str() + numbers + 2, "%lf,%lf", &semiMajor,
                        &inverseFlattening) != 2 ||
            semiMajor <= 0.0)
        {
            message = "the terrain's map projection names no ellipsoid";
            return false;
        }
        double degrees = 0.0;
        if (wktNumber(wkt, "central_meridian", projection, degrees) !=
            std::string::npos)
            centralMeridian = degrees * kRadian;
        if (wktNumber(wkt, "latitude_of_origin", projection, degrees) !=
            std::string::npos)
            latitudeOfOrigin = degrees * kRadian;
        wktNumber(wkt, "scale_factor", projection, scale);
        wktNumber(wkt, "false_easting", projection, falseEasting);
        wktNumber(wkt, "false_northing", projection, falseNorthing);
        // The map unit is the first UNIT after the projection's name; the
        // one before it belongs to the angles.
        const size_t unitAt = lower.find("unit[\"", projection);
        if (unitAt != std::string::npos)
        {
            const size_t comma = lower.find("\",", unitAt + 6);
            if (comma != std::string::npos)
                unit = std::strtod(wkt.c_str() + comma + 2, nullptr);
        }
        if (unit <= 0.0)
            unit = 1.0;
        return true;
    }

    /*!
     * \brief Map coordinates to latitude and longitude.
     * \param[in]  x         Easting, map units.
     * \param[in]  y         Northing, map units.
     * \param[out] latitude  Radians, north positive.
     * \param[out] longitude Radians, east positive.
     */
    void inverse(double x, double y, double &latitude,
                 double &longitude) const
    {
        const double f =
            inverseFlattening > 0.0 ? 1.0 / inverseFlattening : 0.0;
        const double n = f / (2.0 - f);
        const double n2 = n * n, n3 = n2 * n;
        const double radius =
            semiMajor / (1.0 + n) * (1.0 + n2 / 4.0 + n2 * n2 / 64.0);
        const std::array<double, 3> alpha = {
            n / 2.0 - 2.0 * n2 / 3.0 + 5.0 * n3 / 16.0,
            13.0 * n2 / 48.0 - 3.0 * n3 / 5.0, 61.0 * n3 / 240.0};
        const std::array<double, 3> beta = {
            n / 2.0 - 2.0 * n2 / 3.0 + 37.0 * n3 / 96.0,
            n2 / 48.0 + n3 / 15.0, 17.0 * n3 / 480.0};
        const std::array<double, 3> delta = {
            2.0 * n - 2.0 * n2 / 3.0 - 2.0 * n3,
            7.0 * n2 / 3.0 - 8.0 * n3 / 5.0, 56.0 * n3 / 15.0};

        // The northing of the latitude of origin, along the meridian.
        const double e = std::sqrt(f * (2.0 - f));
        const double conformal0 = std::atan(std::sinh(
            std::asinh(std::tan(latitudeOfOrigin)) -
            e * std::atanh(e * std::sin(latitudeOfOrigin))));
        double xi0 = conformal0;
        for (int j = 0; j < 3; ++j)
            xi0 += alpha[static_cast<size_t>(j)] *
                   std::sin(2.0 * (j + 1) * conformal0);

        const double xi = (y - falseNorthing) * unit / (scale * radius) + xi0;
        const double eta = (x - falseEasting) * unit / (scale * radius);
        double xiPrime = xi, etaPrime = eta;
        for (int j = 0; j < 3; ++j)
        {
            const double k = 2.0 * (j + 1);
            xiPrime -= beta[static_cast<size_t>(j)] * std::sin(k * xi) *
                       std::cosh(k * eta);
            etaPrime -= beta[static_cast<size_t>(j)] * std::cos(k * xi) *
                        std::sinh(k * eta);
        }
        const double conformal =
            std::asin(std::sin(xiPrime) / std::cosh(etaPrime));
        latitude = conformal;
        for (int j = 0; j < 3; ++j)
            latitude += delta[static_cast<size_t>(j)] *
                        std::sin(2.0 * (j + 1) * conformal);
        longitude = centralMeridian +
                    std::atan2(std::sinh(etaPrime), std::cos(xiPrime));
    }

    /*!
     * \brief The angle from true north to grid north, clockwise.
     * \param[in] latitude  Radians.
     * \param[in] longitude Radians.
     * \returns The grid convergence, radians: positive east of the central
     *          meridian in the northern hemisphere.
     */
    [[nodiscard]] double convergence(double latitude, double longitude) const
    {
        return std::atan(std::tan(longitude - centralMeridian) *
                         std::sin(latitude));
    }
};

// ── The terrain ───────────────────────────────────────────────────────────

/*!
 * \brief A terrain raster, read in squares as the scan reaches them.
 *
 * Only the squares a scan touches are read and kept, as 4-byte numbers, so
 * a raster that is mostly empty outside a corridor costs memory only for
 * the corridor. Heights are in the raster's vertical unit and must be in
 * the unit of its map coordinates. The raster must be north-up. It is a file
 * or a raster that another component holds.
 */
class Terrain
{
  public:
    /*!
     * \brief Opens the raster and reads its frame; no heights yet.
     * \param[in]  path    The raster file.
     * \param[out] message Why it was refused.
     * \returns false when the file cannot be opened, has no band, or is
     *          rotated.
     */
    bool open(const std::string &path, std::string &message)
    {
        if (!m_raster.open(path, message))
            return false;
        std::vector<double> transform;
        if (m_raster.bandCount() < 1 ||
            !m_raster.getGeoTransform(transform) || transform.size() != 6)
        {
            message = "the terrain \"" + path +
                      "\" has no band or no map position";
            return false;
        }
        m_band = m_raster.firstBand();
        m_hasNoData = m_band.getNoDataValue(m_noData);
        m_projection = m_raster.projectionRef();
        m_block = [this](int x, int y, int width, int tall,
                         std::vector<double> &values) {
            return m_band.readBlock(x, y, width, tall, values);
        };
        return frame(m_raster.xSize(), m_raster.ySize(), transform.data(),
                     message);
    }

    /*!
     * \brief Takes a raster that another component holds; reads no heights
     *        yet.
     * \param[in]  raster  The raster; must outlive this object.
     * \param[out] message Why it was refused.
     * \returns false when it has no band, holds other than whole or real
     *          numbers, or is rotated.
     */
    bool open(const HydroCouple::Spatial::IRaster &raster,
              std::string &message)
    {
        const HydroCouple::Spatial::IRasterBand *band =
            raster.rasterBandCount() > 0 ? raster.getRasterBand(0) : nullptr;
        if (!band)
        {
            message = "the supplied terrain has no band";
            return false;
        }
        using Type = HydroCouple::Spatial::IRaster::RasterDataType;
        switch (band->dataType())
        {
        case Type::Byte:    m_block = blockOf<uint8_t>(band, DataKind::UInt8); break;
        case Type::UInt16:  m_block = blockOf<uint16_t>(band, DataKind::UInt16); break;
        case Type::Int16:   m_block = blockOf<int16_t>(band, DataKind::Int16); break;
        case Type::UInt32:  m_block = blockOf<uint32_t>(band, DataKind::UInt32); break;
        case Type::Int32:   m_block = blockOf<int32_t>(band, DataKind::Int32); break;
        case Type::Float32: m_block = blockOf<float>(band, DataKind::Float32); break;
        case Type::Float64: m_block = blockOf<double>(band, DataKind::Float64); break;
        default:
            message = "the supplied terrain does not hold heights";
            return false;
        }
        m_noData = band->noData();
        m_hasNoData = !std::isnan(m_noData);
        const HydroCouple::Spatial::ISpatialReferenceSystem *reference =
            raster.spatialReferenceSystem();
        m_projection = reference ? reference->srText() : std::string();
        std::array<double, 6> transform{};
        raster.geoTransformation(transform.data());
        return frame(static_cast<int>(raster.xSize()),
                     static_cast<int>(raster.ySize()), transform.data(),
                     message);
    }

    //! \returns The smaller side of a cell, map units: the scan's step.
    [[nodiscard]] double cellSize() const { return std::min(m_dx, m_dy); }

    //! \returns The well-known text of the raster's map projection.
    [[nodiscard]] const std::string &projection() const
    {
        return m_projection;
    }

    /*!
     * \brief The height at a map position, between the four nearest cell
     *        centers.
     * \param[in]  x      Easting.
     * \param[in]  y      Northing.
     * \param[out] height The height.
     * \returns false outside the raster, or where one of the four cells
     *          has no value.
     */
    bool height(double x, double y, double &height)
    {
        const double column = (x - m_west) / m_dx - 0.5;
        const double row = (m_north - y) / m_dy - 0.5;
        const double column0 = std::floor(column), row0 = std::floor(row);
        if (column0 < 0.0 || row0 < 0.0 || column0 + 1.0 >= m_columns ||
            row0 + 1.0 >= m_rows)
            return false;
        const int c = static_cast<int>(column0), r = static_cast<int>(row0);
        const float a = cell(c, r), b = cell(c + 1, r), d = cell(c, r + 1),
                    e = cell(c + 1, r + 1);
        if (std::isnan(a) || std::isnan(b) || std::isnan(d) || std::isnan(e))
            return false;
        const double u = column - column0, v = row - row0;
        height = (a * (1.0 - u) + b * u) * (1.0 - v) +
                 (d * (1.0 - u) + e * u) * v;
        return true;
    }

  private:
    //! Reads a block of cells, row after row from the north-west: its first
    //! column and row, its width and height, and where the values go.
    using Block =
        std::function<bool(int, int, int, int, std::vector<double> &)>;

    /*!
     * \brief A reader for a supplied raster band of one kind of number.
     * \tparam T The band's number.
     * \param[in] band The band.
     * \param[in] kind The standard's name for \p T.
     * \returns The reader.
     */
    template <typename T>
    static Block blockOf(const HydroCouple::Spatial::IRasterBand *band,
                         DataKind kind)
    {
        return [band, kind](int x, int y, int width, int tall,
                            std::vector<double> &values) {
            std::vector<T> raw(static_cast<size_t>(width) *
                               static_cast<size_t>(tall));
            const std::array<int64_t, 2> shape = {tall, width};
            BufferDescriptor destination;
            destination.data = raw.data();
            destination.kind = kind;
            destination.rank = 2;
            destination.shape = shape.data();
            if (!band->read(x, y, width, tall, destination))
                return false;
            values.assign(raw.begin(), raw.end());
            return true;
        };
    }

    /*!
     * \brief Keeps the raster's size and position, and sets up its squares.
     * \param[in]  columns   Cells across.
     * \param[in]  rows      Cells down.
     * \param[in]  transform The six numbers from cells to map positions, as
     *                       GDAL orders them.
     * \param[out] message   Why it was refused.
     * \returns false when the raster is empty or not north-up.
     */
    bool frame(int columns, int rows, const double *transform,
               std::string &message)
    {
        if (columns < 1 || rows < 1 || transform[2] != 0.0 ||
            transform[4] != 0.0 || transform[1] <= 0.0 || transform[5] >= 0.0)
        {
            message = "the terrain must be north-up and hold cells";
            return false;
        }
        m_columns = columns;
        m_rows = rows;
        m_west = transform[0];
        m_north = transform[3];
        m_dx = transform[1];
        m_dy = -transform[5];
        m_tilesAcross = (m_columns + kTile - 1) / kTile;
        const int tilesDown = (m_rows + kTile - 1) / kTile;
        m_tiles.clear();
        m_tiles.resize(static_cast<size_t>(m_tilesAcross) *
                       static_cast<size_t>(tilesDown));
        m_read.assign(m_tiles.size(), 0);
        return true;
    }

    /*!
     * \brief One cell's height.
     * \param[in] column Inside the raster.
     * \param[in] row    Inside the raster.
     * \returns The height, or NaN where the raster has no value.
     */
    float cell(int column, int row)
    {
        const size_t tile = static_cast<size_t>(row / kTile) *
                                static_cast<size_t>(m_tilesAcross) +
                            static_cast<size_t>(column / kTile);
        if (!m_read[tile])
            readTile(tile, column / kTile, row / kTile);
        const float *values = m_tiles[tile].get();
        return values ? values[(row % kTile) * kTile + column % kTile]
                      : std::numeric_limits<float>::quiet_NaN();
    }

    /*!
     * \brief Reads one square from the file; a square without any value is
     *        not kept.
     * \param[in] tile   Its place in the list.
     * \param[in] across Its column of squares.
     * \param[in] down   Its row of squares.
     */
    void readTile(size_t tile, int across, int down)
    {
        m_read[tile] = 1;
        const int x = across * kTile, y = down * kTile;
        const int width = std::min(kTile, m_columns - x);
        const int tall = std::min(kTile, m_rows - y);
        std::vector<double> values;
        if (!m_block(x, y, width, tall, values))
            return;
        auto kept = std::make_unique<float[]>(kTile * kTile);
        std::fill_n(kept.get(), kTile * kTile,
                    std::numeric_limits<float>::quiet_NaN());
        bool any = false;
        for (int r = 0; r < tall; ++r)
            for (int c = 0; c < width; ++c)
            {
                const double value =
                    values[static_cast<size_t>(r) * static_cast<size_t>(width) +
                           static_cast<size_t>(c)];
                if (std::isnan(value) || (m_hasNoData && value == m_noData))
                    continue;
                kept[r * kTile + c] = static_cast<float>(value);
                any = true;
            }
        if (any)
            m_tiles[tile] = std::move(kept);
    }

    SDK::Spatial::Raster m_raster;     //!< The open file; closed when the terrain is supplied.
    SDK::Spatial::RasterBand m_band;   //!< Its first band.
    Block m_block;                     //!< Reads heights from whichever it is.
    std::string m_projection;          //!< Well-known text of the map projection.
    int m_columns = 0;                 //!< Cells across.
    int m_rows = 0;                    //!< Cells down.
    int m_tilesAcross = 0;             //!< Squares across.
    double m_west = 0.0;               //!< Easting of the raster's west edge.
    double m_north = 0.0;              //!< Northing of its north edge.
    double m_dx = 1.0;                 //!< Cell width.
    double m_dy = 1.0;                 //!< Cell height.
    double m_noData = 0.0;             //!< The value that stands for none.
    bool m_hasNoData = false;          //!< Whether the raster declares one.
    std::vector<std::unique_ptr<float[]>> m_tiles; //!< The squares read; null where empty.
    std::vector<char> m_read;          //!< 1 once a square was asked for.
};

// ── Longwave and rock ─────────────────────────────────────────────────────

/*!
 * \brief A formula for the share of a black body's longwave that a clear sky
 *        sends down to open ground.
 */
struct SkyFormula
{
    const char *name;   //!< In `sky_longwave_model`.
    double coefficient; //!< Its first number as published.
    bool humid;         //!< Whether it uses the vapor pressure.
    //! The emissivity from the first number, the vapor pressure in hPa and
    //! the air temperature in K.
    double (*emissivity)(double coefficient, double vapor, double air);
};

/*!
 * The choices of `sky_longwave_model`: Brutsaert (1975); Brunt (1932) with
 * the vapor term 0.031 sqrt(mmHg) of QUAL2K, which the OpenSWMM engine uses
 * too; and Swinbank (1963), which knows no humidity.
 */
constexpr std::array<SkyFormula, 3> kSkyFormulas = {{
    {"brutsaert", 1.24, true,
     [](double coefficient, double vapor, double air) {
         return coefficient * std::pow(vapor / air, 1.0 / 7.0);
     }},
    {"brunt", 0.6, true,
     [](double coefficient, double vapor, double) {
         return coefficient + 0.027 * std::sqrt(vapor);
     }},
    {"swinbank", 0.937e-5, false,
     [](double coefficient, double, double air) {
         return coefficient * air * air;
     }},
}};

/*!
 * \brief The vapor pressure of the air.
 * \param[in] air      Air temperature, K.
 * \param[in] humidity Relative humidity, percent; held to 0 to 100.
 * \returns The relative humidity times the saturation pressure
 *          6.112 exp(17.62 t / (243.12 + t)), t in degC; hPa.
 */
double vaporPressure(double air, double humidity)
{
    const double celsius = air - kKelvin;
    return std::clamp(humidity, 0.0, 100.0) / 100.0 * 6.112 *
           std::exp(17.62 * celsius / (243.12 + celsius));
}

//! \returns The squared sine of the angle whose tangent is \p rise.
double squaredSine(double rise) { return rise * rise / (1.0 + rise * rise); }

/*!
 * \brief Share of an even sky's light that reaches a tilted face.
 *
 * The form of Dozier and Frew (1990) for a face of any tilt: over all
 * directions, the light from the zenith down to the horizon, weighted by
 * the angle at which it meets the face. In each direction the horizon is
 * the terrain's or the face's own plane, whichever stands higher.
 * \param[in] east,north,up The face's unit normal.
 * \param[in] horizon       kPatchFan tangents of the terrain's horizon,
 *                          0 or more, clockwise from grid north.
 * \returns 1 for a level face under an open sky; (1 + cos slope) / 2 for
 *          a tilted face with a level horizon.
 */
double facingSkyView(double east, double north, double up,
                     const float *horizon)
{
    const double slope = std::acos(std::clamp(up, -1.0, 1.0));
    const double aspect = std::atan2(east, north);
    double sum = 0.0;
    for (int k = 0; k < kPatchFan; ++k)
    {
        const double toward =
            std::cos(2.0 * kPi * k / kPatchFan - aspect);
        const double own = std::atan(-std::tan(slope) * toward);
        const double open =
            kPi / 2.0 - std::max(std::atan(double(horizon[k])), own);
        sum += std::cos(slope) * std::sin(open) * std::sin(open) +
               std::sin(slope) * toward *
                   (open - std::sin(open) * std::cos(open));
    }
    return sum / kPatchFan;
}

/*!
 * \brief The thicknesses of the rock's layers, from the surface down.
 * \returns kRockLayers thicknesses, m, that start at kRockFirstLayer, grow
 *          by one factor from layer to layer, and add up to kRockDepth.
 */
std::array<double, kRockLayers> rockLayers()
{
    double low = 1.0 + 1e-9, high = 3.0;
    for (int i = 0; i < 60; ++i)
    {
        const double growth = 0.5 * (low + high);
        const double depth = kRockFirstLayer *
                             (std::pow(growth, kRockLayers) - 1.0) /
                             (growth - 1.0);
        (depth < kRockDepth ? low : high) = growth;
    }
    std::array<double, kRockLayers> layers{};
    for (int i = 0; i < kRockLayers; ++i)
        layers[i] = kRockFirstLayer * std::pow(0.5 * (low + high), i);
    return layers;
}

/*!
 * \brief A terrain cell the water sees, found by the horizon scan.
 */
struct Hit
{
    double x = 0.0;     //!< Easting.
    double y = 0.0;     //!< Northing.
    double z = 0.0;     //!< Height of the terrain there.
    double share = 0.0; //!< Share of the target's view that it fills.
    double east = 0.0;  //!< The ground's unit normal there, east part.
    double north = 0.0; //!< Its north part.
    double up = 1.0;    //!< Its upward part.
};

/*!
 * \brief One terrain cell that stands for a rock face: which way it looks
 *        and what hides the sun and the sky from it.
 */
struct Patch
{
    double east = 0.0;    //!< Unit normal, east part.
    double north = 0.0;   //!< Unit normal, north part.
    double up = 1.0;      //!< Unit normal, upward part.
    double skyView = 1.0; //!< Share of an even sky's light it receives.
    //! Tangent of its horizon, 0 or more, clockwise from grid north.
    std::array<float, kPatchFan> horizon{};
};

/*!
 * \brief The rock seen from a zone that looks one way and is about equally
 *        steep, with the temperatures of its layers.
 */
struct Face
{
    int aspect = 0;       //!< Compass direction it looks to, 0 (north) to kAspects - 1, clockwise.
    int slope = 0;        //!< Steepness band, 0 (flattest) to kSlopes - 1.
    double skyView = 1.0; //!< Mean of its patches.
    std::array<Patch, kPatches> patches; //!< The cells that stand for it.
    std::array<double, kRockLayers> temperature{}; //!< Of the layers, K.
    double surface = 0.0; //!< Temperature of the rock's surface, K.
    double albedo = 0.0;  //!< Share of the shortwave it reflects.
    //! Shortwave that reaches it from the sun and the sky, per W/m2 of the
    //! shade-free shortwave; mean over the time step and the patches.
    double light = 0.0;
};

/*!
 * \brief A rock face in the view of one target.
 */
struct View
{
    size_t face = 0;    //!< The face, in the list of all.
    double share = 0.0; //!< Share of the target's view that it fills.
};

/*!
 * \brief Targets near each other that share their rock faces, and with them
 *        the rock's temperatures.
 */
struct Zone
{
    //! Its first target: the zone's weather and sun are taken there.
    size_t target = 0;
    //! Its first target that sees any rock: what the rock faces see of each
    //! other is taken from its view.
    size_t viewer = 0;
    //! Its face of each kind (aspect x kSlopes + slope), in the list of all;
    //! -1 for a kind that no target of the zone sees.
    std::array<int, kAspects * kSlopes> faces;
    bool started = false; //!< Whether the rock has temperatures yet.
    bool known = false;   //!< Whether they follow the weather of this time.
    //! Shortwave that the rock sends to other rock, per W/m2 of the
    //! shade-free shortwave.
    double shine = 0.0;

    //! \param[in] first The zone's first target.
    explicit Zone(size_t first) : target(first), viewer(first)
    {
        faces.fill(-1);
    }
};

// ── Targets ───────────────────────────────────────────────────────────────

/*!
 * \brief One vertex of a target, as the mesh or the targets file gives it.
 */
struct Vertex
{
    double x = 0.0;     //!< Easting.
    double y = 0.0;     //!< Northing.
    double z = kNaN;    //!< Height of the water surface; NaN when not given.
    double width = 0.0; //!< Width of the water across the line; 0: one point.
};

/*!
 * \brief A point on the water from which the horizon is scanned.
 */
struct Sample
{
    double x = 0.0;  //!< Easting.
    double y = 0.0;  //!< Northing.
    double z = kNaN; //!< Height of the eye; NaN until the terrain is read.
};

/*!
 * \brief A consumer's element: its vertices, its sample points and what
 *        the scan found for it.
 */
struct Target
{
    std::string id;               //!< As in the mesh or the targets file.
    std::vector<Vertex> vertices; //!< In file order.
    bool area = false;            //!< Whether the vertices go round a mesh face.
    size_t firstSample = 0;       //!< Its first sample in the list of all.
    size_t sampleCount = 0;       //!< How many samples follow.
    double latitude = 0.0;        //!< Of the middle of its samples, radians.
    double longitude = 0.0;       //!< Of the middle of its samples, radians.
    double convergence = 0.0;     //!< True north to grid north there, radians.
    double skyView = 1.0;         //!< Mean of its samples.
    double meanHorizon = 0.0;     //!< Mean horizon angle of its samples, radians.
    size_t zone = 0;              //!< Whose rock faces it sees.
    size_t firstView = 0;         //!< Its first rock face in the list of all views.
    size_t viewCount = 0;         //!< How many rock faces follow.
};

/*!
 * \brief The sunshine on one target in the current time step.
 */
struct Light
{
    double measured = kNaN;    //!< Shade-free shortwave, W/m2; NaN when not given.
    double direct = 0.0;       //!< Share of the direct beam that arrives.
    double diffuseShare = 1.0; //!< Share of the measured shortwave that is diffuse.
    double ring = 0.0;         //!< Share of the diffuse light that comes from round the sun.
    double sine = 0.0;         //!< Mean sine of the sun's elevation, 0 when it is down.
    //! Direct beam, with the diffuse light from round the sun, on a surface
    //! that faces the sun, per W/m2 of the shade-free shortwave; 0 when the
    //! sun is down or on the horizon.
    double beam = 0.0;
};

/*!
 * \brief Reads the targets file.
 *
 * A comma-separated file with a header naming at least `id`, `x` and `y`,
 * and optionally `z` and `width`; other columns are ignored. Each row is
 * one vertex. Rows that follow each other with the same `id` are one
 * target: one row is a point, several are a line along the water. Blank
 * lines and lines starting with '#' are skipped.
 * \param[in]  path    The file.
 * \param[out] targets One entry per target, in file order.
 * \param[out] message Why the file was refused.
 * \returns false when the file cannot be opened or read.
 */
bool readTargets(const std::string &path, std::vector<Target> &targets,
                 std::string &message)
{
    std::ifstream file(path);
    if (!file)
    {
        message = "Cannot open the targets file \"" + path + "\"";
        return false;
    }
    auto split = [](const std::string &line) {
        std::vector<std::string> fields;
        std::stringstream stream(line);
        std::string field;
        while (std::getline(stream, field, ','))
            fields.push_back(trimmed(field));
        return fields;
    };
    int idAt = -1, xAt = -1, yAt = -1, zAt = -1, widthAt = -1, lineNumber = 0;
    std::string line;
    while (std::getline(file, line))
    {
        ++lineNumber;
        line = trimmed(line);
        if (line.empty() || line[0] == '#')
            continue;
        const std::vector<std::string> fields = split(line);
        const std::string where =
            "Targets file line " + std::to_string(lineNumber);
        if (idAt < 0)
        {
            for (size_t k = 0; k < fields.size(); ++k)
            {
                std::string name = fields[k];
                std::transform(name.begin(), name.end(), name.begin(),
                               ::tolower);
                if (name == "id")         idAt = static_cast<int>(k);
                else if (name == "x")     xAt = static_cast<int>(k);
                else if (name == "y")     yAt = static_cast<int>(k);
                else if (name == "z")     zAt = static_cast<int>(k);
                else if (name == "width") widthAt = static_cast<int>(k);
            }
            if (idAt < 0 || xAt < 0 || yAt < 0)
            {
                message = "The targets file's first line must name the "
                          "columns id, x and y";
                return false;
            }
            continue;
        }
        const int needed = std::max({idAt, xAt, yAt, zAt, widthAt});
        if (static_cast<int>(fields.size()) <= needed)
        {
            message = where + " has fewer columns than the header";
            return false;
        }
        Vertex vertex;
        if (!parseNumber(fields[static_cast<size_t>(xAt)], vertex.x) ||
            !parseNumber(fields[static_cast<size_t>(yAt)], vertex.y))
        {
            message = where + ": cannot read x and y as numbers";
            return false;
        }
        if (zAt >= 0 && !fields[static_cast<size_t>(zAt)].empty() &&
            !parseNumber(fields[static_cast<size_t>(zAt)], vertex.z))
        {
            message = where + ": cannot read z as a number";
            return false;
        }
        if (widthAt >= 0 && !fields[static_cast<size_t>(widthAt)].empty() &&
            (!parseNumber(fields[static_cast<size_t>(widthAt)],
                          vertex.width) ||
             vertex.width < 0.0))
        {
            message = where + ": cannot read width as a number of 0 or more";
            return false;
        }
        const std::string &id = fields[static_cast<size_t>(idAt)];
        if (id.empty())
        {
            message = where + " has no id";
            return false;
        }
        if (targets.empty() || targets.back().id != id)
        {
            for (const Target &target : targets)
                if (target.id == id)
                {
                    message = where + ": the rows of target \"" + id +
                              "\" do not follow each other";
                    return false;
                }
            targets.emplace_back();
            targets.back().id = id;
        }
        targets.back().vertices.push_back(vertex);
    }
    if (targets.empty())
    {
        message = "The targets file \"" + path + "\" holds no targets";
        return false;
    }
    return true;
}

/*!
 * \brief The height of the water over the faces of a mesh package.
 * \param[in] package The package.
 * \returns The mean height of each face's nodes, which is the bed, plus the
 *          face's initial depth; empty when the package gives no depths.
 */
std::vector<double> waterLevels(const IO::MeshPackage &package)
{
    std::vector<double> levels = package.initialDepth;
    const IO::MeshDefinition &mesh = package.mesh;
    for (size_t f = 0; f < levels.size(); ++f)
    {
        const int64_t from = mesh.faceNodeOffsets[f];
        const int64_t to = mesh.faceNodeOffsets[f + 1];
        for (int64_t k = from; k < to; ++k)
            levels[f] += mesh.nodeZ[static_cast<size_t>(
                             mesh.faceNodes[static_cast<size_t>(k)])] /
                         static_cast<double>(to - from);
    }
    return levels;
}

/*!
 * \brief Makes one target of every face of a mesh or, when it has none, of
 *        every edge.
 *
 * An edge follows its course when the mesh gives one and else runs straight
 * between its nodes. Faces take the names given for them and edges the
 * mesh's own; without, an element is called by its place in the mesh,
 * counted from 0.
 * \param[in]  mesh    The mesh.
 * \param[in]  faceIds Names of the faces; ignored unless one per face.
 * \param[in]  surface Height of the water surface per face; empty: not
 *                     known.
 * \param[in]  width   Width of the water along the edges.
 * \param[out] targets One entry per element, in the order of the mesh.
 * \param[out] message Why the mesh was refused.
 * \returns false when the mesh does not hold together, has neither faces
 *          nor edges, or gives two elements one name.
 */
bool meshTargets(const IO::MeshDefinition &mesh,
                 const std::vector<std::string> &faceIds,
                 const std::vector<double> &surface, double width,
                 std::vector<Target> &targets, std::string &message)
{
    if (!mesh.validate(message))
        return false;
    const bool areas = mesh.faceCount() > 0;
    const size_t count =
        static_cast<size_t>(areas ? mesh.faceCount() : mesh.edgeCount());
    if (count == 0)
    {
        message = "The mesh has neither faces nor edges";
        return false;
    }
    const std::vector<std::string> &names = areas ? faceIds : mesh.edgeIds;
    auto node = [&mesh](int64_t n) {
        const size_t i = static_cast<size_t>(n);
        return Vertex{mesh.nodeX[i], mesh.nodeY[i],
                      mesh.nodeZ.empty() ? kNaN : mesh.nodeZ[i], 0.0};
    };
    std::set<std::string> used;
    targets.resize(count);
    for (size_t e = 0; e < count; ++e)
    {
        Target &target = targets[e];
        target.id = names.size() == count ? names[e] : std::to_string(e);
        target.area = areas;
        if (!used.insert(target.id).second)
        {
            message = "Two elements of the mesh are called \"" + target.id +
                      "\"";
            return false;
        }
        if (areas)
        {
            for (int64_t k = mesh.faceNodeOffsets[e];
                 k < mesh.faceNodeOffsets[e + 1]; ++k)
                target.vertices.push_back(
                    node(mesh.faceNodes[static_cast<size_t>(k)]));
            // The nodes' heights are the bed's, not the water's.
            for (Vertex &vertex : target.vertices)
                vertex.z = surface.size() == count ? surface[e] : kNaN;
        }
        else if (!mesh.edgeLineOffsets.empty())
        {
            for (int64_t k = mesh.edgeLineOffsets[e];
                 k < mesh.edgeLineOffsets[e + 1]; ++k)
            {
                const size_t i = static_cast<size_t>(k);
                target.vertices.push_back(
                    {mesh.edgeLineX[i], mesh.edgeLineY[i],
                     mesh.edgeLineZ.empty() ? kNaN : mesh.edgeLineZ[i],
                     width});
            }
        }
        else
            for (const int64_t n : mesh.edgeNodes[e])
            {
                target.vertices.push_back(node(n));
                target.vertices.back().width = width;
            }
    }
    return true;
}

/*!
 * \brief The network that the lines of a targets file form.
 *
 * Every target is an edge that keeps its name and its course. Lines that
 * begin or end at the same position share a node there.
 * \param[in] targets The targets, each a line.
 * \returns The network, called `network`.
 */
IO::MeshDefinition networkOf(const std::vector<Target> &targets)
{
    IO::MeshDefinition network;
    network.meshName = "network";
    std::map<std::pair<double, double>, int64_t> nodes;
    auto node = [&](const Vertex &vertex) {
        const auto [at, added] = nodes.try_emplace(
            {vertex.x, vertex.y}, static_cast<int64_t>(nodes.size()));
        if (added)
        {
            network.nodeX.push_back(vertex.x);
            network.nodeY.push_back(vertex.y);
        }
        return at->second;
    };
    network.edgeLineOffsets.push_back(0);
    for (const Target &target : targets)
    {
        const int64_t from = node(target.vertices.front());
        network.edgeNodes.push_back({from, node(target.vertices.back())});
        network.edgeIds.push_back(target.id);
        for (const Vertex &vertex : target.vertices)
        {
            network.edgeLineX.push_back(vertex.x);
            network.edgeLineY.push_back(vertex.y);
        }
        network.edgeLineOffsets.push_back(
            static_cast<int64_t>(network.edgeLineX.size()));
    }
    return network;
}

/*!
 * \brief Places the sample points of a mesh face.
 *
 * The box around the face is cut into equal parts of about \p spacing, and
 * the middle of each part that lies in the face is a sample. A face smaller
 * than that gets one sample, at its centroid.
 * \param[in]     ring    The face's corners in order, at least 3.
 * \param[in]     spacing Distance between samples, above 0.
 * \param[in,out] samples The list the new samples are added to.
 */
void placeAreaSamples(const std::vector<Vertex> &ring, double spacing,
                      std::vector<Sample> &samples)
{
    double west = ring[0].x, east = west, south = ring[0].y, north = south;
    double area = 0.0, x = 0.0, y = 0.0;
    for (size_t i = 0, j = ring.size() - 1; i < ring.size(); j = i++)
    {
        west = std::min(west, ring[i].x);
        east = std::max(east, ring[i].x);
        south = std::min(south, ring[i].y);
        north = std::max(north, ring[i].y);
        // Measured from the first corner: map coordinates are large and
        // the products would lose the centroid's last digits.
        const double ax = ring[j].x - ring[0].x, ay = ring[j].y - ring[0].y;
        const double bx = ring[i].x - ring[0].x, by = ring[i].y - ring[0].y;
        const double cross = ax * by - bx * ay;
        area += cross;
        x += (ax + bx) * cross;
        y += (ay + by) * cross;
    }
    const int across =
        std::max(1, static_cast<int>(std::lround((east - west) / spacing)));
    const int down =
        std::max(1, static_cast<int>(std::lround((north - south) / spacing)));
    const size_t before = samples.size();
    for (int r = 0; r < down && across * down > 1; ++r)
        for (int c = 0; c < across; ++c)
        {
            const double px = west + (c + 0.5) * (east - west) / across;
            const double py = south + (r + 0.5) * (north - south) / down;
            bool inside = false;
            for (size_t i = 0, j = ring.size() - 1; i < ring.size(); j = i++)
                if ((ring[i].y > py) != (ring[j].y > py) &&
                    px < ring[i].x + (ring[j].x - ring[i].x) *
                                         (py - ring[i].y) /
                                         (ring[j].y - ring[i].y))
                    inside = !inside;
            if (inside)
                samples.push_back({px, py, ring[0].z});
        }
    if (samples.size() == before)
        samples.push_back({ring[0].x + (area != 0.0 ? x / (3.0 * area) : 0.0),
                           ring[0].y + (area != 0.0 ? y / (3.0 * area) : 0.0),
                           ring[0].z});
}

/*!
 * \brief Places the sample points of one target.
 *
 * A point target gets one sample and a mesh face those of
 * placeAreaSamples(). A line gets a sample in the middle of
 * each of its equal stretches of about \p spacing, and, where the line has
 * a width, \p across samples spread over that width at right angles to the
 * line, each in the middle of an equal share of it.
 * \param[in]     target  The target; its vertices are read.
 * \param[in]     spacing Distance between samples along a line, above 0.
 * \param[in]     across  Samples across the width, at least 1.
 * \param[in,out] samples The list the new samples are added to.
 */
void placeSamples(const Target &target, double spacing, int across,
                  std::vector<Sample> &samples)
{
    const std::vector<Vertex> &v = target.vertices;
    if (target.area)
    {
        placeAreaSamples(v, spacing, samples);
        return;
    }
    double length = 0.0;
    for (size_t k = 1; k < v.size(); ++k)
        length += std::hypot(v[k].x - v[k - 1].x, v[k].y - v[k - 1].y);
    if (length <= 0.0)
    {
        samples.push_back({v.front().x, v.front().y, v.front().z});
        return;
    }
    const int stretches =
        std::max(1, static_cast<int>(std::lround(length / spacing)));
    size_t k = 1;
    double before = 0.0; // Length of the line up to vertex k - 1.
    for (int i = 0; i < stretches; ++i)
    {
        const double at = (i + 0.5) * length / stretches;
        double piece = std::hypot(v[k].x - v[k - 1].x, v[k].y - v[k - 1].y);
        while (k + 1 < v.size() && before + piece < at)
        {
            before += piece;
            ++k;
            piece = std::hypot(v[k].x - v[k - 1].x, v[k].y - v[k - 1].y);
        }
        const double part = piece > 0.0 ? (at - before) / piece : 0.0;
        const double x = v[k - 1].x + (v[k].x - v[k - 1].x) * part;
        const double y = v[k - 1].y + (v[k].y - v[k - 1].y) * part;
        const double z = v[k - 1].z + (v[k].z - v[k - 1].z) * part;
        const double width =
            v[k - 1].width + (v[k].width - v[k - 1].width) * part;
        const int count = width > 0.0 && piece > 0.0 ? across : 1;
        for (int j = 0; j < count; ++j)
        {
            const double offset = ((j + 0.5) / count - 0.5) * width;
            // The line's left-hand normal.
            samples.push_back(
                {x - (v[k].y - v[k - 1].y) / std::max(piece, 1e-12) * offset,
                 y + (v[k].x - v[k - 1].x) / std::max(piece, 1e-12) * offset,
                 z});
        }
    }
}

// ── Arguments and outputs of the component's own ──────────────────────────

/*!
 * \brief An argument that takes a raster (`terrain`, `terrain_albedo_map`):
 *        the name of a file, or a raster that another component supplies.
 */
class RasterArgument : public Argument1DString
{
  public:
    /*!
     * \brief Creates the argument, empty.
     * \param[in] id         Its ID.
     * \param[in] dimension  Its one dimension; borrowed.
     * \param[in] definition What its text is; borrowed.
     * \param[in] component  The component it belongs to.
     */
    RasterArgument(std::string_view id, Dimension *dimension,
                   ValueDefinition *definition, IModelComponent *component)
      : Argument1DString(id, dimension, 1, definition, component)
    {
        addFileFilter("Rasters (*.tif *.tiff *.asc *.img *.vrt)");
        addValidComponentDataItemType<
            HydroCouple::Spatial::IRasterComponentDataItem>();
    }

    //! Takes a file name and forgets a supplied raster.
    [[nodiscard]] bool initialize(const std::string &value,
                                  ArgumentInputType type,
                                  std::string &message) override
    {
        if (!Argument1DString::initialize(value, type, message))
            return false;
        m_supplied = nullptr;
        return true;
    }

    /*!
     * \brief Takes the raster of another component's item; it is read in
     *        the component's prepare() and must live until then.
     */
    [[nodiscard]] bool initialize(const IComponentDataItem &item,
                                  std::string &message) override
    {
        const auto *source =
            dynamic_cast<const HydroCouple::Spatial::IRasterComponentDataItem
                             *>(&item);
        if (!source || !source->raster())
        {
            message = id() + " must come from an item that holds a raster";
            return false;
        }
        m_supplied = source->raster();
        (*this)[0].clear();
        return true;
    }

    //! \returns Whether neither a file nor a raster is given.
    [[nodiscard]] bool empty()
    {
        return !m_supplied && trimmed((*this)[0]).empty();
    }

    /*!
     * \brief Opens the raster given.
     * \param[out] raster  Receives it.
     * \param[out] message Why it was refused.
     * \returns false when it was refused.
     */
    [[nodiscard]] bool open(Terrain &raster, std::string &message)
    {
        return m_supplied ? raster.open(*m_supplied, message)
                          : raster.open(trimmed((*this)[0]), message);
    }

    //! \returns The supplied raster; null when the raster is a file.
    [[nodiscard]] const HydroCouple::Spatial::IRaster *supplied() const
    {
        return m_supplied;
    }

  private:
    const HydroCouple::Spatial::IRaster *m_supplied = nullptr; //!< Borrowed.
};

/*!
 * \brief An output on the faces of a mesh, so that a host can draw it and a
 *        consumer can see which mesh it is on.
 */
class FaceOutput
    : public IdBasedOutputDouble,
      public virtual HydroCouple::Spatial::IPolyhedralSurfaceComponentDataItem
{
  public:
    /*!
     * \brief Creates the output with one value per face.
     * \param[in] id        Its ID.
     * \param[in] names     The faces' names.
     * \param[in] quantity  What the values are; borrowed.
     * \param[in] component The component it belongs to.
     * \param[in] mesh      The argument that holds the mesh; borrowed.
     */
    FaceOutput(std::string_view id, const std::vector<std::string> &names,
               Quantity *quantity, IModelComponent *component,
               const SDK::Spatial::PolyhedralSurfaceArgument *mesh)
      : IdBasedOutputDouble(id, names, quantity, component), m_mesh(mesh)
    {
    }

    //! \returns The mesh, as the `mesh` argument shows it.
    [[nodiscard]] HydroCouple::Spatial::IPolyhedralSurface *
    polyhedralSurface() const override
    {
        return m_mesh->polyhedralSurface();
    }
    //! \returns Face.
    [[nodiscard]] HydroCouple::Spatial::MeshLocation location() const override
    {
        return HydroCouple::Spatial::MeshLocation::Face;
    }
    //! \returns Scalar.
    [[nodiscard]] HydroCouple::Spatial::SpatialDataType
    meshDataType() const override
    {
        return HydroCouple::Spatial::SpatialDataType::Scalar;
    }
    //! \returns Unknown: the values have no direction.
    [[nodiscard]] HydroCouple::Spatial::VectorBasis
    vectorBasis() const override
    {
        return HydroCouple::Spatial::VectorBasis::Unknown;
    }
    //! \returns The dimension of the faces.
    [[nodiscard]] IDimension *entityDimension() const override
    {
        return identifierDimension();
    }

  private:
    const SDK::Spatial::PolyhedralSurfaceArgument *m_mesh; //!< Borrowed.
};

/*!
 * \brief The lines that the line targets run along, shared by the outputs.
 */
struct Lines
{
    //! One per target.
    std::vector<std::unique_ptr<SDK::Spatial::LineStringAdapter>> lines;
    SDK::Spatial::EnvelopeAdapter envelope; //!< Around all of them.
};

/*!
 * \brief An output on lines, so that a host can draw it.
 */
class LineOutput : public IdBasedOutputDouble,
                   public virtual HydroCouple::Spatial::IGeometryComponentDataItem
{
  public:
    /*!
     * \brief Creates the output with one value per line.
     * \param[in] id        Its ID.
     * \param[in] names     The lines' names.
     * \param[in] quantity  What the values are; borrowed.
     * \param[in] component The component it belongs to.
     * \param[in] lines     The lines.
     */
    LineOutput(std::string_view id, const std::vector<std::string> &names,
               Quantity *quantity, IModelComponent *component,
               std::shared_ptr<Lines> lines)
      : IdBasedOutputDouble(id, names, quantity, component),
        m_lines(std::move(lines))
    {
    }

    //! \returns LineString.
    [[nodiscard]] HydroCouple::Spatial::IGeometry::GeometryType
    geometryType() const override
    {
        return HydroCouple::Spatial::IGeometry::GeometryType::LineString;
    }
    //! \returns How many lines there are.
    [[nodiscard]] int64_t geometryCount() const override
    {
        return static_cast<int64_t>(m_lines->lines.size());
    }
    //! \returns The line of the element \p index.
    [[nodiscard]] HydroCouple::Spatial::IGeometry *
    geometry(int64_t index) const override
    {
        return m_lines->lines.at(static_cast<size_t>(index)).get();
    }
    //! \returns The dimension of the lines.
    [[nodiscard]] IDimension *geometryDimension() const override
    {
        return identifierDimension();
    }
    //! \returns The box around all lines.
    [[nodiscard]] HydroCouple::Spatial::IEnvelope *envelope() const override
    {
        return &m_lines->envelope;
    }

  private:
    std::shared_ptr<Lines> m_lines; //!< The lines of all outputs.
};

// ── The component ─────────────────────────────────────────────────────────

/*!
 * \brief Shade factors, sky view factors and scaled shortwave for targets
 *        under terrain.
 *
 * A HydroCouple::Temporal::ITimeModelComponent on the SDK's
 * AbstractModelComponent. It steps through time on the clock of
 * `start_time`; `utc_offset` says how that clock differs from universal
 * time. After prepare() the outputs hold the values of the start time, and
 * each update() moves one `time_step` on, until `end_time`.
 *
 * A target is an element of the consumer's own mesh, given by `mesh`: a
 * face, or, in a mesh without faces, an edge (a pipe, a river reach) along
 * its course. `targets` gives points and lines in a table instead.
 *
 * Every output is a rank-1 Float64 item with one value per target, in the
 * order of the mesh or the table, and with the targets' names
 * (IIdBasedComponentDataItem). Outputs on faces also carry the mesh
 * (IPolyhedralSurfaceComponentDataItem) and outputs on lines the lines
 * (IGeometryComponentDataItem). A value at time t is the mean over the window
 * of one time step centered on t, from sun positions every `time_substep`
 * at most; the two sun angles are those at t itself.
 *
 * With `output_file` set, every time is also written to a NetCDF file (CF
 * and UGRID) that holds the mesh as it was given: the same nodes, faces and
 * edges in the same order, with the values on them. The mesh of a layered
 * file keeps its layers; the radiation arrives at the water surface, so the
 * values are on the faces.
 *
 * | Output | Unit | Meaning |
 * | --- | --- | --- |
 * | `sky_view_factor` | - | Share of the sky dome that is open, weighted as a level surface receives diffuse light: the mean over all directions of the squared cosine of the horizon angle (Dozier and Frew 1990) |
 * | `shade_factor` | - | Share of the direct beam that the terrain keeps from the target; 1 when the sun is down |
 * | `direct_factor` | - | 1 - `shade_factor` |
 * | `diffuse_factor` | - | Share of the diffuse light that arrives: r `direct_factor` + (1 - r) `sky_view_factor`, with r the share that comes from round the sun |
 * | `shortwave_factor` | - | Shortwave at the water divided by the measured shade-free shortwave: (1 - d) `direct_factor` + d `diffuse_factor` + what the terrain reflects, with d the diffuse share |
 * | `shortwave_direct`, `shortwave_diffuse`, `shortwave_reflected`, `shortwave_incident` | W/m2 | The three parts at the water surface, before the water's own reflection, and their sum; NaN when no measured shortwave is given |
 * | `solar_elevation`, `solar_azimuth` | degree | The sun at the target; azimuth from true north through east |
 * | `longwave_sky` | W/m2 | Longwave from the sky at the water: the sky's longwave on open ground times `sky_view_factor` |
 * | `longwave_terrain` | W/m2 | Longwave from the terrain the target sees, however far it is, through the rest of the view |
 * | `longwave_incident` | W/m2 | Their sum, before the water's own reflection |
 * | `terrain_temperature` | degC | The temperature at which the terrain the target sees radiates as a black body |
 *
 * The longwave needs the input `air_temperature`, and `relative_humidity`
 * or `longwave_above`; without them the four outputs are NaN and prepare()
 * says so. The sky's longwave on open ground is `longwave_above` when it is
 * connected, else a clear sky by the formula `sky_longwave_model` with the
 * cloud of Crawford and Duchon (1999). With `rock_temperature` = `air` the
 * terrain radiates at the air temperature. With `energy_balance`, which
 * also needs the measured shortwave, the terrain each target sees is sorted
 * into rock faces by the way they look and their steepness, and each face
 * has its own temperature from what it takes up, radiates, passes to the
 * air and conducts into the rock (see heatRock() and warm()). Targets in the
 * same square of `rock_zone_size` share their rock faces: a mesh has many
 * cells that see the same walls. The rock
 * starts at the air temperature: a run should begin some days before its
 * results are used. The air between far terrain and the target is left
 * out.
 *
 * The measured shortwave comes from the input `shortwave_above` when it is
 * connected (one value for all targets or one per target), else from the
 * argument `shortwave_above_series`. With neither, the factors are still
 * given: `shortwave_factor` then splits direct from diffuse as under a
 * clear sky and prepare() says so in its status message.
 *
 * The diffuse share d is that of the input `diffuse_above`, measured diffuse
 * shortwave, where it has a value. Elsewhere `diffuse_model` gives it from
 * the clearness index, the measured shortwave over the shortwave above the
 * air. When the sun is down or on the horizon, d is 1.
 *
 * A clear sky is brightest near the sun. With `diffuse_sky` = `ring` the
 * share r of the diffuse light comes from the sun's own direction and is
 * shaded with it; r is the direct beam over the sun's strength above the air
 * (Hay and Davies 1980), 0 under a dull sky. The rest, or with `even` all of
 * it, comes evenly from the whole sky.
 *
 * With `terrain_reflection` = `lit_rock` the light the terrain reflects to
 * the water comes from the same rock faces: each reflects its own albedo's
 * share of the sun, sky and reflected light that reach it (see lightRock()).
 * With `uniform` all the terrain in view reflects `terrain_albedo` of the
 * shade-free shortwave, whether it is in the sun or not.
 *
 * Ownership: it creates its arguments and exchange items with `new` and
 * only registers them with the base class, which lists but never deletes
 * them. It is driven from one thread at a time.
 */
class TerrainRadiationComponent
    : public AbstractModelComponent,
      public virtual HydroCouple::Temporal::ITimeModelComponent
{
  public:
    /*!
     * \brief Creates the component in the Created state.
     * \param[in] id The instance ID; the info passes
     *               `terrainradiation.instance`.
     */
    explicit TerrainRadiationComponent(std::string_view id)
      : AbstractModelComponent(id, "Terrain Radiation")
    {
    }

    /*!
     * \brief Checks what a run needs beyond what initialize() checked.
     * \returns "No targets: set the mesh or the targets argument" and "No
     *          terrain: set the terrain argument", when they apply. The
     *          status is Invalid when the list is not empty and Valid
     *          otherwise.
     */
    std::vector<std::string> validate() override
    {
        setStatus(ComponentStatus::Validating);
        std::vector<std::string> problems;
        if (m_targets.empty())
            problems.emplace_back(
                "No targets: set the mesh or the targets argument");
        if (m_terrainArgument->empty())
            problems.emplace_back("No terrain: set the terrain argument");
        setStatus(problems.empty() ? ComponentStatus::Valid
                                   : ComponentStatus::Invalid);
        return problems;
    }

    /*!
     * \brief Opens the terrain, scans the horizons, and writes the values
     *        of the start time to the outputs.
     *
     * Moves to Updated with a message that gives the number of targets and
     * samples, the mean sky view factor, how many scan lines left the
     * terrain before `search_distance`, and where the measured shortwave
     * comes from. Moves to Failed with the reason when a connected input
     * gets values for another number of targets, when the terrain cannot be
     * used, when a sample lies off the terrain, or when the output folder or
     * file cannot be written.
     */
    void prepare() override
    {
        setStatus(ComponentStatus::Preparing);
        std::string message;
        if (!inputsFit(message) || !scan(message) || !openFiles(message))
        {
            setStatus(ComponentStatus::Failed, message);
            return;
        }
        m_step = 0;
        m_current.setJulianDay(m_start);
        applyInputValues();
        compute();
        std::string failure;
        if (!record(failure))
            setStatus(ComponentStatus::Failed, failure);
        else
            setStatus(ComponentStatus::Updated, message);
    }

    /*!
     * \brief Moves one time step on and writes that time's values.
     *
     * Reports Updated with the message "stepped", or Done once the time
     * has reached `end_time`. Moves to Failed when the output file cannot
     * be written.
     */
    void update(const std::vector<IOutput *> &requiredOutputs = {}) override
    {
        setStatus(ComponentStatus::Updating);
        ++m_step;
        m_current.setJulianDay(m_start + m_step * m_timeStep / 86400.0);
        applyInputValues();
        compute();
        std::string failure;
        if (!record(failure))
        {
            setStatus(ComponentStatus::Failed, failure);
            return;
        }
        updateOutputValues(requiredOutputs);
        setStatus(m_step >= m_steps ? ComponentStatus::Done
                                    : ComponentStatus::Updated,
                  "stepped");
    }

    //! Closes the output files and moves through Finishing to Finished.
    void finish() override
    {
        setStatus(ComponentStatus::Finishing);
        m_files.clear();
        m_writer.reset();
        setStatus(ComponentStatus::Finished);
    }

    //! \returns The time the outputs hold, on the clock of `start_time`.
    [[nodiscard]] HydroCouple::Temporal::IDateTime *
    currentDateTime() const override
    {
        return const_cast<SDK::Temporal::TimeData *>(&m_current);
    }

    //! \returns `start_time` to `end_time`.
    [[nodiscard]] HydroCouple::Temporal::ITimeSpan *
    simulationPeriod() const override
    {
        return const_cast<SDK::Temporal::TimeSpan *>(&m_period);
    }

    //! \returns The time the next update() moves to; the current time once
    //!          the run has reached `end_time`.
    [[nodiscard]] double nextDateTimeJulianDay() const override
    {
        return m_start +
               std::min(m_step + 1, m_steps) * m_timeStep / 86400.0;
    }

  protected:
    /*!
     * \brief Creates the arguments with their defaults.
     *
     * | Argument | Default | Meaning |
     * | --- | --- | --- |
     * | `terrain` | empty | Terrain raster in a map projection with heights in the unit of the map: a file, or a raster item of another component |
     * | `mesh` | empty | The consumer's own mesh, in the terrain's map projection: a UGRID file or a mesh package. One target per face, or per edge where the mesh has no faces |
     * | `targets` | empty | Instead of `mesh`, a targets file: columns `id`, `x`, `y`, and optionally `z` (height of the water surface) and `width` |
     * | `edge_width` | 0 | Width of the water along the edges of `mesh`, map units |
     * | `water_level` | none | Height of the water surface where neither the mesh nor the targets give it. The eye is at the highest of this, the target's own height and the terrain |
     * | `start_time`, `end_time` | 2000-01-01 00:00, one day later | The run, as "YYYY-MM-DD HH:MM" or "MM/DD/YYYY HH:MM" |
     * | `time_step` | 900 | Seconds between output times |
     * | `time_substep` | 300 | Longest step, in seconds, between the sun positions tried inside a time step |
     * | `utc_offset` | none | Hours the clock of `start_time` is ahead of universal time (Arizona: -7). Must be given: a wrong one moves every shadow |
     * | `latitude`, `longitude` | none | Degrees north and east, for a terrain without a map projection; all targets then share them and grid north is true north |
     * | `sample_spacing` | 100 | Distance between sample points along a target line, map units |
     * | `cross_samples` | 3 | Sample points across the width of a line |
     * | `azimuth_count` | 360 | Directions of the horizon scan |
     * | `search_distance` | 10000 | How far the scan looks, map units |
     * | `diffuse_model` | disc | The split of the measured shortwave where `diffuse_above` does not give it: `disc` (Maxwell 1987) or `erbs` (Erbs et al. 1982) |
     * | `diffuse_sky` | ring | Where the diffuse light comes from: `ring` puts part of it round the sun, `even` spreads it over the whole sky |
     * | `terrain_reflection` | lit_rock | The light the terrain reflects: `lit_rock` takes it from each rock face by the light that reaches it; `uniform` takes all terrain as lit like open ground |
     * | `terrain_albedo` | 0.2 | Share of the shortwave the terrain reflects |
     * | `terrain_albedo_map` | empty | That share by place, 0 to 1, in the terrain's map projection: a raster file, or a raster item of another component. `terrain_albedo` holds where it has no value. With `lit_rock` only |
     * | `sky_longwave_model` | brutsaert | The clear sky's longwave when it is not measured: `brutsaert`, `brunt` or `swinbank`, see kSkyFormulas |
     * | `sky_emissivity_coefficient` | none | The first number of that formula, to fit it to measurements; as published when not given: 1.24, 0.6 or 0.937e-5 |
     * | `rock_temperature` | energy_balance | How warm the rock is that the water sees: `energy_balance` works it out per rock face; `air` takes the air temperature |
     * | `rock_emissivity` | 0.92 | Share of a black body's longwave the rock sends out, and of the incoming longwave it takes up |
     * | `rock_conductivity` | 2.5 | W/m/K; 0 leaves the rock's surface without heat storage |
     * | `rock_density` | 2500 | kg/m3 |
     * | `rock_heat_capacity` | 800 | J/kg/K |
     * | `rock_air_exchange` | 5.7 | Heat passed between the rock and still air, W/m2/K (McAdams 1954, for a smooth plate in wind below 5 m/s) |
     * | `rock_wind_exchange` | 3.8 | Its growth with the wind, W/m2/K per m/s; 0 makes the exchange the same in any wind |
     * | `rock_zone_size` | 0 | Side of the squares, map units, in which targets share rock faces and their temperatures; 0 gives each target its own |
     * | `shortwave_above_series` | empty | Measured shade-free shortwave, W/m2, with times as Julian days on the clock of `start_time`; used when the input is not connected |
     * | `output_folder` | empty | Where to write `targets.csv` and one table per output |
     * | `output_file` | empty | NetCDF file to write the outputs to, on the mesh |
     * | `output_fields` | empty | IDs of the outputs to write, separated by commas; empty: all that change in time and have values, and in the file the sky view factor |
     */
    void createArguments() override
    {
        m_text.reset(Quantity::unitLess("Text"));
        m_number.reset(Quantity::unitLess("Number"));
        m_count.reset(Quantity::unitLess("Count"));
        std::vector<std::string> splits;
        for (const DiffuseModel &model : kDiffuseModels)
            splits.emplace_back(model.name);
        m_diffuseQuality = std::make_unique<Quality>("Diffuse model", splits);
        m_diffuseSkyQuality = std::make_unique<Quality>(
            "Diffuse sky", std::vector<std::string>{"ring", "even"});
        m_rockQuality = std::make_unique<Quality>(
            "Rock temperature",
            std::vector<std::string>{"energy_balance", "air"});
        m_reflectionQuality = std::make_unique<Quality>(
            "Terrain reflection",
            std::vector<std::string>{"lit_rock", "uniform"});
        std::vector<std::string> formulas;
        for (const SkyFormula &formula : kSkyFormulas)
            formulas.emplace_back(formula.name);
        m_skyQuality =
            std::make_unique<Quality>("Sky longwave model", formulas);
        m_fluxUnit = std::make_unique<Unit>("W/m2", 1.0, 0.0);
        using D = HydroCouple::IUnitDimensions::FundamentalUnitDimension;
        m_fluxUnit->dimensionsInternal()->setPower(D::Mass, 1.0);
        m_fluxUnit->dimensionsInternal()->setPower(D::Time, -3.0);
        m_flux = std::make_unique<Quantity>("Shortwave", typeid(double),
                                            m_fluxUnit.get());

        auto text = [this](const char *id, const char *value,
                           ValueDefinition *definition, bool optional) {
            auto *argument = new Argument1DString(id, &m_scalarDimension, 1,
                                                  definition, this);
            (*argument)[0] = std::string(value);
            argument->setIsOptional(optional);
            addArgument(argument);
            return argument;
        };
        auto number = [this](const char *id, double value, bool optional) {
            auto *argument = new Argument1DDouble(id, &m_scalarDimension, 1,
                                                  m_number.get(), this);
            (*argument)[0] = value;
            argument->setIsOptional(optional);
            addArgument(argument);
            return argument;
        };
        auto count = [this](const char *id, int value) {
            auto *argument = new Argument1DInt(id, &m_scalarDimension, 1,
                                               m_count.get(), this);
            (*argument)[0] = value;
            addArgument(argument);
            return argument;
        };

        m_terrainArgument = new RasterArgument("terrain", &m_scalarDimension,
                                               m_text.get(), this);
        addArgument(m_terrainArgument);
        m_meshArgument =
            new SDK::Spatial::PolyhedralSurfaceArgument("mesh", this);
        m_meshArgument->setIsOptional(true);
        addArgument(m_meshArgument);
        m_targetsArgument = text("targets", "", m_text.get(), true);
        m_targetsArgument->addFileFilter("Targets (*.csv)");
        m_startArgument =
            text("start_time", "2000-01-01 00:00", m_text.get(), false);
        m_endArgument =
            text("end_time", "2000-01-02 00:00", m_text.get(), false);
        m_timeStepArgument = number("time_step", 900.0, false);
        m_substepArgument = number("time_substep", 300.0, false);
        m_utcOffsetArgument = number("utc_offset", kNaN, false);
        m_latitudeArgument = number("latitude", kNaN, true);
        m_longitudeArgument = number("longitude", kNaN, true);
        m_widthArgument = number("edge_width", 0.0, false);
        m_levelArgument = number("water_level", kNaN, true);
        m_spacingArgument = number("sample_spacing", 100.0, false);
        m_crossArgument = count("cross_samples", 3);
        m_azimuthArgument = count("azimuth_count", 360);
        m_searchArgument = number("search_distance", 10000.0, false);
        m_diffuseArgument = text("diffuse_model", kDiffuseModels[0].name,
                                 m_diffuseQuality.get(), false);
        m_diffuseSkyArgument =
            text("diffuse_sky", "ring", m_diffuseSkyQuality.get(), false);
        m_reflectionArgument = text("terrain_reflection", "lit_rock",
                                    m_reflectionQuality.get(), false);
        m_albedoArgument = number("terrain_albedo", 0.2, false);
        m_albedoMapArgument =
            new RasterArgument("terrain_albedo_map", &m_scalarDimension,
                               m_text.get(), this);
        m_albedoMapArgument->setIsOptional(true);
        addArgument(m_albedoMapArgument);
        m_skyArgument = text("sky_longwave_model", kSkyFormulas[0].name,
                             m_skyQuality.get(), false);
        m_skyCoefficientArgument =
            number("sky_emissivity_coefficient", kNaN, true);
        m_rockArgument = text("rock_temperature", "energy_balance",
                              m_rockQuality.get(), false);
        m_emissivityArgument = number("rock_emissivity", 0.92, false);
        m_conductivityArgument = number("rock_conductivity", 2.5, false);
        m_densityArgument = number("rock_density", 2500.0, false);
        m_capacityArgument = number("rock_heat_capacity", 800.0, false);
        m_airExchangeArgument = number("rock_air_exchange", 5.7, false);
        m_windExchangeArgument = number("rock_wind_exchange", 3.8, false);
        m_zoneArgument = number("rock_zone_size", 0.0, false);

        m_seriesArgument = new SDK::Temporal::TimeSeriesArgumentDouble(
            "shortwave_above_series", "Measured shade-free shortwave", this,
            &m_timeDimension, m_flux.get());
        m_seriesArgument->setIsOptional(true);
        addArgument(m_seriesArgument);

        m_folderArgument = text("output_folder", "", m_text.get(), true);
        m_fileArgument = text("output_file", "", m_text.get(), true);
        m_fileArgument->addFileFilter("NetCDF (*.nc)");
        m_fieldsArgument = text("output_fields", "", m_text.get(), true);
    }

    /*!
     * \brief Latches and checks the arguments, and reads the targets from
     *        the mesh or the targets file.
     *
     * With both empty the component is valid and has no targets yet:
     * a host initializes components just to see what they are.
     * \param[out] message Why the arguments were refused, or cleared.
     * \returns false when a value is out of range, a time cannot be read,
     *          the mesh or the targets file cannot be used, or both are
     *          given.
     */
    bool initializeArguments(std::string &message) override
    {
        m_targets.clear();
        m_samples.clear();

        m_timeStep = (*m_timeStepArgument)[0];
        m_substep = (*m_substepArgument)[0];
        m_spacing = (*m_spacingArgument)[0];
        m_cross = (*m_crossArgument)[0];
        m_azimuths = (*m_azimuthArgument)[0];
        m_search = (*m_searchArgument)[0];
        m_albedo = (*m_albedoArgument)[0];
        m_utcOffset = (*m_utcOffsetArgument)[0];
        m_emissivity = (*m_emissivityArgument)[0];
        m_conductivity = (*m_conductivityArgument)[0];
        m_density = (*m_densityArgument)[0];
        m_capacity = (*m_capacityArgument)[0];
        m_airExchange = (*m_airExchangeArgument)[0];
        m_windExchange = (*m_windExchangeArgument)[0];
        m_level = (*m_levelArgument)[0];
        m_zoneSize = (*m_zoneArgument)[0];

        if (!parseDateTime((*m_startArgument)[0], m_start) ||
            !parseDateTime((*m_endArgument)[0], m_end))
        {
            message = "start_time and end_time must read as \"YYYY-MM-DD "
                      "HH:MM\" or \"MM/DD/YYYY HH:MM\"";
            return false;
        }
        if (!(m_end >= m_start))
        {
            message = "end_time is before start_time";
            return false;
        }
        if (!(m_timeStep > 0.0) || !(m_substep > 0.0))
        {
            message = "time_step and time_substep must be above 0";
            return false;
        }
        if (!(m_spacing > 0.0) || m_cross < 1)
        {
            message = "sample_spacing must be above 0 and cross_samples at "
                      "least 1";
            return false;
        }
        if (m_azimuths < 4 || !(m_search > 0.0))
        {
            message = "azimuth_count must be at least 4 and search_distance "
                      "above 0";
            return false;
        }
        if (!(m_albedo >= 0.0 && m_albedo <= 1.0))
        {
            message = "terrain_albedo must lie in [0, 1]";
            return false;
        }
        const std::string split = trimmed((*m_diffuseArgument)[0]);
        m_diffuseModel = nullptr;
        for (const DiffuseModel &model : kDiffuseModels)
            if (split == model.name)
                m_diffuseModel = &model;
        if (!m_diffuseModel)
        {
            message = "diffuse_model \"" + split +
                      "\" is not known; the choices are: disc, erbs";
            return false;
        }
        const std::string diffuseSky = trimmed((*m_diffuseSkyArgument)[0]);
        if (diffuseSky != "ring" && diffuseSky != "even")
        {
            message = "diffuse_sky \"" + diffuseSky +
                      "\" is not known; the choices are: ring, even";
            return false;
        }
        m_ring = diffuseSky == "ring";
        const std::string rock = trimmed((*m_rockArgument)[0]);
        if (rock != "energy_balance" && rock != "air")
        {
            message = "rock_temperature \"" + (*m_rockArgument)[0] +
                      "\" is not known; the choices are: energy_balance, air";
            return false;
        }
        m_rockByBalance = rock == "energy_balance";
        const std::string reflection = trimmed((*m_reflectionArgument)[0]);
        if (reflection != "lit_rock" && reflection != "uniform")
        {
            message = "terrain_reflection \"" + reflection +
                      "\" is not known; the choices are: lit_rock, uniform";
            return false;
        }
        m_litRock = reflection == "lit_rock";
        if (!m_litRock && !m_albedoMapArgument->empty())
        {
            message = "terrain_albedo_map needs terrain_reflection lit_rock";
            return false;
        }
        const std::string sky = trimmed((*m_skyArgument)[0]);
        std::string known;
        m_sky = nullptr;
        for (const SkyFormula &formula : kSkyFormulas)
        {
            known += (known.empty() ? "" : ", ") + std::string(formula.name);
            if (sky == formula.name)
                m_sky = &formula;
        }
        if (!m_sky)
        {
            message = "sky_longwave_model \"" + sky +
                      "\" is not known; the choices are: " + known;
            return false;
        }
        m_skyCoefficient = (*m_skyCoefficientArgument)[0];
        if (std::isnan(m_skyCoefficient))
            m_skyCoefficient = m_sky->coefficient;
        if (!(m_skyCoefficient > 0.0))
        {
            message = "sky_emissivity_coefficient must be above 0";
            return false;
        }
        if (!(m_zoneSize >= 0.0) || !((*m_widthArgument)[0] >= 0.0))
        {
            message = "rock_zone_size and edge_width must be 0 or more";
            return false;
        }
        if (!(m_emissivity >= 0.0 && m_emissivity <= 1.0))
        {
            message = "rock_emissivity must lie in [0, 1]";
            return false;
        }
        if (!(m_conductivity >= 0.0) || !(m_density > 0.0) ||
            !(m_capacity > 0.0))
        {
            message = "rock_conductivity must be 0 or more, and rock_density "
                      "and rock_heat_capacity above 0";
            return false;
        }
        // With neither, the rock's surface could not lose heat.
        if (!(m_airExchange >= 0.0) || !(m_windExchange >= 0.0) ||
            !(m_emissivity + m_airExchange > 0.0))
        {
            message = "rock_air_exchange and rock_wind_exchange must be 0 or "
                      "more, and rock_air_exchange above 0 when "
                      "rock_emissivity is 0";
            return false;
        }
        m_steps = static_cast<long>(
            std::llround((m_end - m_start) * 86400.0 / m_timeStep));
        m_period.setJulianDay(m_start);
        m_period.setDuration(m_end - m_start);
        m_current.setJulianDay(m_start);
        m_step = 0;

        const std::string path = trimmed((*m_targetsArgument)[0]);
        if (path.empty() && !m_meshArgument->hasMesh())
        {
            message.clear();
            return true;
        }
        if (!path.empty() && m_meshArgument->hasMesh())
        {
            message = "Give mesh or targets, not both";
            return false;
        }
        if (std::isnan(m_utcOffset) || std::abs(m_utcOffset) > 14.0)
        {
            message = "utc_offset must be given: the hours the clock of "
                      "start_time is ahead of universal time, -14 to 14";
            return false;
        }
        m_layering = {};
        if (path.empty())
        {
            const auto &package = m_meshArgument->meshPackage();
            if (!package)
                readLayering();
            if (!meshTargets(m_meshArgument->mesh(),
                             package ? package->faceIds
                                     : std::vector<std::string>(),
                             package ? waterLevels(*package)
                                     : m_layering.surface,
                             (*m_widthArgument)[0], m_targets, message))
                return false;
        }
        else if (!readTargets(path, m_targets, message))
            return false;
        for (Target &target : m_targets)
        {
            target.firstSample = m_samples.size();
            placeSamples(target, m_spacing, m_cross, m_samples);
            target.sampleCount = m_samples.size() - target.firstSample;
        }
        message.clear();
        return true;
    }

    /*!
     * \brief Creates the inputs, each with one value per target.
     *
     * | Input | Unit | Meaning |
     * | --- | --- | --- |
     * | `shortwave_above` | W/m2 | Measured shade-free shortwave |
     * | `diffuse_above` | W/m2 | Its diffuse part, measured; `diffuse_model` works it out when not connected and where it has no value |
     * | `air_temperature` | degC | Air temperature at the target |
     * | `relative_humidity` | % | Relative humidity at the target |
     * | `wind_speed` | m/s | Wind along the rock; still air when not connected |
     * | `cloud_cover` | - | Share of the sky under cloud, 0 to 1; a clear sky when not connected |
     * | `longwave_above` | W/m2 | Measured longwave from the whole sky on open ground; replaces the one worked out from air temperature, humidity and cloud |
     */
    void createInputs() override
    {
        using D = HydroCouple::IUnitDimensions::FundamentalUnitDimension;
        m_temperatureUnit = std::make_unique<Unit>("degC", 1.0, kKelvin);
        m_temperatureUnit->dimensionsInternal()->setPower(D::Temperature, 1.0);
        m_temperature = std::make_unique<Quantity>(
            "Temperature", typeid(double), m_temperatureUnit.get());
        m_percentUnit = std::make_unique<Unit>("%", 0.01, 0.0);
        m_percent = std::make_unique<Quantity>(
            "Relative humidity", typeid(double), m_percentUnit.get());
        m_speedUnit = std::make_unique<Unit>("m/s", 1.0, 0.0);
        m_speedUnit->dimensionsInternal()->setPower(D::Length, 1.0);
        m_speedUnit->dimensionsInternal()->setPower(D::Time, -1.0);
        m_speed = std::make_unique<Quantity>("Wind speed", typeid(double),
                                             m_speedUnit.get());
        m_share.reset(Quantity::unitLess("Share"));
        m_longwave = std::make_unique<Quantity>("Longwave", typeid(double),
                                                m_fluxUnit.get());

        const int length =
            std::max<int>(static_cast<int>(m_targets.size()), 1);
        auto input = [this, length](const char *id, const char *caption,
                                    Quantity *quantity) {
            auto *item = new Input1DDouble(id, &m_targetDimension, length,
                                           quantity, this);
            item->setCaption(caption);
            addInput(item);
            return item;
        };
        m_shortwaveAbove = input("shortwave_above",
                                 "Measured shade-free shortwave",
                                 m_flux.get());
        m_diffuseAbove = input("diffuse_above",
                               "Measured diffuse part of that shortwave",
                               m_flux.get());
        m_airTemperature = input("air_temperature", "Air temperature",
                                 m_temperature.get());
        m_humidity = input("relative_humidity", "Relative humidity",
                           m_percent.get());
        m_wind = input("wind_speed", "Wind speed", m_speed.get());
        m_cloud = input("cloud_cover", "Share of the sky under cloud",
                        m_share.get());
        m_longwaveAbove = input("longwave_above",
                                "Measured longwave from the sky on open ground",
                                m_longwave.get());
    }

    /*!
     * \brief Creates the outputs listed for the class, one value per target,
     *        on the faces or the lines the targets are.
     */
    void createOutputs() override
    {
        m_factor.reset(Quantity::unitLess("Factor"));
        m_angleUnit = std::make_unique<Unit>("degree", kRadian, 0.0);
        m_angle = std::make_unique<Quantity>("Angle", typeid(double),
                                             m_angleUnit.get());
        std::vector<std::string> names;
        bool allLines = !m_targets.empty();
        for (const Target &target : m_targets)
        {
            names.push_back(target.id);
            allLines = allLines && !target.area && target.vertices.size() > 1;
        }
        if (names.empty())
            names.emplace_back("none");
        auto lines = std::make_shared<Lines>();
        if (allLines)
        {
            SDK::Spatial::Envelope around;
            for (const Target &target : m_targets)
            {
                SDK::Spatial::LineString line;
                for (const Vertex &vertex : target.vertices)
                    line.addPoint({vertex.x, vertex.y});
                around.expandToInclude(line.envelope());
                lines->lines.push_back(
                    std::make_unique<SDK::Spatial::LineStringAdapter>(
                        line, target.id,
                        static_cast<int64_t>(lines->lines.size())));
            }
            lines->envelope.setEnvelope(around);
        }
        const bool areas = !m_targets.empty() && m_targets.front().area;
        auto output = [&](const char *id, const char *caption,
                          Quantity *quantity) {
            IdBasedOutputDouble *item =
                areas ? new FaceOutput(id, names, quantity, this,
                                       m_meshArgument)
                : allLines
                    ? static_cast<IdBasedOutputDouble *>(
                          new LineOutput(id, names, quantity, this, lines))
                    : new IdBasedOutputDouble(id, names, quantity, this);
            item->setCaption(caption);
            addOutput(item);
            return item;
        };
        m_skyView = output("sky_view_factor", "Sky view factor",
                           m_factor.get());
        m_shade = output("shade_factor",
                         "Share of the direct beam the terrain keeps off",
                         m_factor.get());
        m_directFactor = output(
            "direct_factor", "Share of the direct beam that arrives",
            m_factor.get());
        m_diffuseFactor = output(
            "diffuse_factor", "Share of the diffuse light that arrives",
            m_factor.get());
        m_shortwaveFactor = output(
            "shortwave_factor",
            "Shortwave at the water over the measured shade-free shortwave",
            m_factor.get());
        m_direct = output("shortwave_direct",
                          "Direct shortwave at the water", m_flux.get());
        m_diffuse = output("shortwave_diffuse",
                           "Diffuse shortwave at the water", m_flux.get());
        m_reflected = output("shortwave_reflected",
                             "Shortwave reflected by the terrain to the water",
                             m_flux.get());
        m_incident = output("shortwave_incident",
                            "Shortwave at the water, all parts",
                            m_flux.get());
        m_elevation = output("solar_elevation", "Sun above the level horizon",
                             m_angle.get());
        m_azimuth = output("solar_azimuth",
                           "Sun from true north through east", m_angle.get());
        m_longwaveSky = output("longwave_sky",
                               "Longwave from the sky at the water",
                               m_longwave.get());
        m_longwaveTerrain = output("longwave_terrain",
                                   "Longwave from the terrain at the water",
                                   m_longwave.get());
        m_longwaveIncident = output("longwave_incident",
                                    "Longwave at the water, both parts",
                                    m_longwave.get());
        m_terrainTemperature = output(
            "terrain_temperature",
            "Temperature at which the terrain the water sees radiates",
            m_temperature.get());
    }

    //! Drops the targets a failed read collected.
    void initializeFailureCleanUp() override
    {
        m_targets.clear();
        m_samples.clear();
    }

  private:
    /*!
     * \brief Reads the layers of the file `mesh` came from, when it has any.
     *
     * A mesh without layers, or one that is not on a file, leaves them
     * empty.
     */
    void readLayering()
    {
        std::string reference, path, message;
        if (m_meshArgument->serialize(IArgument::ArgumentInputType::JSON,
                                      reference, message) &&
            IO::jsonUriReference(reference, path) &&
            !IO::readVerticalCoordinate(path, m_meshArgument->mesh().meshName,
                                        0, m_layering, message))
            m_layering = {};
    }

    /*!
     * \brief Opens the terrain and finds every sample's horizon.
     *
     * From each sample the scan walks outward in `azimuth_count` map
     * directions, a cell at a time up to `search_distance`, and keeps the
     * steepest angle to the ground, with the drop of the earth's surface
     * taken off. The eye is at the highest of the target's own height,
     * `water_level` and the terrain there.
     * \param[out] message The summary for the status, or the failure.
     * \returns false when the terrain cannot be used or a sample lies off
     *          it.
     */
    [[nodiscard]] bool scan(std::string &message)
    {
        Terrain terrain;
        if (!m_terrainArgument->open(terrain, message))
            return false;
        std::unique_ptr<Terrain> albedoMap;
        if (!m_albedoMapArgument->empty())
        {
            albedoMap = std::make_unique<Terrain>();
            if (!m_albedoMapArgument->open(*albedoMap, message))
            {
                message = "terrain_albedo_map: " + message;
                return false;
            }
        }

        const double latitude = (*m_latitudeArgument)[0] * kRadian;
        const double longitude = (*m_longitudeArgument)[0] * kRadian;
        const bool onePlace = !std::isnan(latitude) && !std::isnan(longitude);
        TransverseMercator projection;
        if (!onePlace && !projection.read(terrain.projection(), message))
        {
            message += "; give latitude and longitude instead";
            return false;
        }
        m_mapUnit = !onePlace && projection.unit == 1.0 ? "m" : "";

        const bool wired = m_shortwaveAbove->provider() != nullptr;
        const bool series = m_seriesArgument->timeSeries() &&
                            m_seriesArgument->timeSeries()->count() > 0;
        m_measured = wired ? Measured::Input
                           : series ? Measured::Series : Measured::None;
        if (m_diffuseAbove->provider() && m_measured == Measured::None)
        {
            message = "diffuse_above needs the shortwave it is a part of: "
                      "connect shortwave_above or set shortwave_above_series";
            return false;
        }
        const bool weather =
            m_airTemperature->provider() != nullptr &&
            (m_humidity->provider() != nullptr || !m_sky->humid ||
             m_longwaveAbove->provider() != nullptr);
        m_rock = !weather ? Rock::None
                          : !m_rockByBalance ? Rock::Air
                          : m_measured == Measured::None ? Rock::None
                                                         : Rock::Balance;
        const bool sorted = m_rock == Rock::Balance || m_litRock;
        size_t mapped = 0;
        m_faces.clear();
        m_views.clear();
        m_zones.clear();
        m_layers = rockLayers();
        std::vector<Hit> hits;
        std::map<std::pair<double, double>, size_t> squares;

        const double step = terrain.cellSize();
        const int steps = static_cast<int>(m_search / step);
        const size_t fan = static_cast<size_t>(m_azimuths);
        std::vector<double> east(fan), north(fan);
        for (size_t k = 0; k < fan; ++k)
        {
            const double azimuth = 2.0 * kPi * static_cast<double>(k) /
                                   static_cast<double>(fan);
            east[k] = std::sin(azimuth);
            north[k] = std::cos(azimuth);
        }

        m_horizon.assign(m_samples.size() * fan, 0.0f);
        long cut = 0;
        double skySum = 0.0;
        for (Target &target : m_targets)
        {
            double sky = 0.0, angle = 0.0, middleX = 0.0, middleY = 0.0;
            for (size_t s = target.firstSample;
                 s < target.firstSample + target.sampleCount; ++s)
            {
                Sample &sample = m_samples[s];
                double ground = 0.0;
                if (!terrain.height(sample.x, sample.y, ground))
                {
                    message = "Target \"" + target.id +
                              "\" has a sample point off the terrain, at " +
                              std::to_string(sample.x) + ", " +
                              std::to_string(sample.y);
                    return false;
                }
                // fmax passes over the heights that are not given.
                sample.z = std::fmax(std::fmax(sample.z, m_level), ground);
                for (size_t k = 0; k < fan; ++k)
                {
                    double steepest = 0.0;
                    int i = 1;
                    for (; i <= steps; ++i)
                    {
                        const double distance = i * step;
                        const double x = sample.x + east[k] * distance;
                        const double y = sample.y + north[k] * distance;
                        double height = 0.0;
                        if (!terrain.height(x, y, height))
                            break;
                        const double rise =
                            (height - sample.z -
                             distance * distance / (2.0 * kEarthRadius)) /
                            distance;
                        if (rise > steepest)
                        {
                            // The ground here stands above everything
                            // nearer: the sample sees it.
                            if (sorted)
                                hits.push_back(
                                    {x, y, height,
                                     squaredSine(rise) -
                                         squaredSine(steepest)});
                            steepest = rise;
                        }
                    }
                    if (i <= steps)
                        ++cut;
                    m_horizon[s * fan + k] = static_cast<float>(steepest);
                    sky += 1.0 / (1.0 + steepest * steepest);
                    angle += std::atan(steepest);
                }
                middleX += sample.x;
                middleY += sample.y;
            }
            const double rays = static_cast<double>(target.sampleCount * fan);
            target.skyView = sky / rays;
            target.meanHorizon = angle / rays;
            skySum += target.skyView;
            middleX /= static_cast<double>(target.sampleCount);
            middleY /= static_cast<double>(target.sampleCount);
            if (sorted)
            {
                const size_t index =
                    static_cast<size_t>(&target - m_targets.data());
                target.zone = m_zones.size();
                if (m_zoneSize > 0.0)
                    target.zone = squares
                                      .try_emplace({std::floor(middleX /
                                                               m_zoneSize),
                                                    std::floor(middleY /
                                                               m_zoneSize)},
                                                   m_zones.size())
                                      .first->second;
                if (target.zone == m_zones.size())
                    m_zones.emplace_back(index);
                if (!sortIntoFaces(terrain, albedoMap.get(), target, hits,
                                   rays, steps, step, mapped, message))
                    return false;
                Zone &zone = m_zones[target.zone];
                if (m_targets[zone.viewer].viewCount == 0)
                    zone.viewer = index;
            }
            hits.clear();
            if (onePlace)
            {
                target.latitude = latitude;
                target.longitude = longitude;
                target.convergence = 0.0;
            }
            else
            {
                projection.inverse(middleX, middleY, target.latitude,
                                   target.longitude);
                target.convergence = projection.convergence(target.latitude,
                                                            target.longitude);
            }
        }

        if (albedoMap && mapped == 0 && !m_faces.empty())
        {
            message = "terrain_albedo_map has no value where the targets see "
                      "terrain; it must be in the terrain's map projection";
            return false;
        }

        std::ostringstream text;
        text << m_targets.size() << " targets, " << m_samples.size()
             << " sample points; mean sky view factor "
             << skySum / static_cast<double>(m_targets.size()) << "; " << cut
             << " of " << m_samples.size() * fan
             << " scan lines left the terrain before the search distance; "
             << (wired ? "shortwave from the input shortwave_above"
                       : series ? "shortwave from shortwave_above_series"
                                : "no measured shortwave: factors only, "
                                  "split as under a clear sky")
             << (m_diffuseAbove->provider()
                     ? ", its diffuse part from the input diffuse_above; "
                     : "; ");
        if (m_litRock)
            text << "light reflected by " << m_faces.size()
                 << " rock faces in " << m_zones.size() << " zones; ";
        if (m_rock == Rock::Balance)
            text << "longwave with the rock's own temperature on "
                 << m_faces.size() << " rock faces in " << m_zones.size()
                 << " zones";
        else if (m_rock == Rock::Air)
            text << "longwave with the rock at air temperature";
        else if (weather)
            text << "no longwave: the rock's energy balance needs measured "
                    "shortwave";
        else
            text << "no longwave: connect air_temperature, and "
                    "relative_humidity or longwave_above";
        message = text.str();
        return true;
    }

    /*!
     * \brief Sorts the terrain a target sees into rock faces and scans the
     *        horizons of the cells that stand for each face.
     *
     * Each hit's share of the view is the growth of the squared sine of
     * the horizon angle that it caused, over the number of scan lines; the
     * shares of a target add up to 1 minus its sky view factor. A face
     * holds the hits that look the same way (the nearest of kAspects
     * compass directions) and are about equally steep (bands of
     * kSlopeBand). kPatches of its hits stand for it: those at the middle
     * of equal parts of its share, in the order the scan found them. In a
     * zone of several targets the face of a kind is made by the first
     * target that sees one; the others see it with their own shares. The
     * face's albedo is the mean over the hits that made it.
     * \param[in,out] terrain The terrain.
     * \param[in,out] albedoMap The albedo by place; null when it is not
     *                        given.
     * \param[in,out] target  The target, with its zone; receives its range
     *                        of views.
     * \param[in,out] hits    The cells its samples see; normals and final
     *                        shares are filled in.
     * \param[in]     rays    Scan lines of the target.
     * \param[in]     steps   Steps of a scan line.
     * \param[in]     step    Length of a step, map units.
     * \param[in,out] mapped  Counts the hits that have a value on the map.
     * \param[out]    message The failure.
     * \returns false when the map holds a value below 0 or above 1.
     */
    [[nodiscard]] bool sortIntoFaces(Terrain &terrain, Terrain *albedoMap,
                                     Target &target, std::vector<Hit> &hits,
                                     double rays, int steps, double step,
                                     size_t &mapped, std::string &message)
    {
        Zone &zone = m_zones[target.zone];
        target.firstView = m_views.size();
        std::array<std::vector<size_t>, kAspects * kSlopes> members;
        std::array<double, kAspects * kSlopes> shares{}, reflected{};
        for (size_t h = 0; h < hits.size(); ++h)
        {
            Hit &hit = hits[h];
            // Where a neighbor has no height the ground counts as level
            // on that side.
            double east = hit.z, west = hit.z, north = hit.z, south = hit.z;
            terrain.height(hit.x + step, hit.y, east);
            terrain.height(hit.x - step, hit.y, west);
            terrain.height(hit.x, hit.y + step, north);
            terrain.height(hit.x, hit.y - step, south);
            const double toEast = (east - west) / (2.0 * step);
            const double toNorth = (north - south) / (2.0 * step);
            const double length =
                std::sqrt(toEast * toEast + toNorth * toNorth + 1.0);
            hit.east = -toEast / length;
            hit.north = -toNorth / length;
            hit.up = 1.0 / length;
            const int turn = static_cast<int>(std::lround(
                std::atan2(hit.east, hit.north) / (2.0 * kPi / kAspects)));
            const int aspect = (turn % kAspects + kAspects) % kAspects;
            const int slope = std::min(
                static_cast<int>(std::acos(hit.up) / kSlopeBand),
                kSlopes - 1);
            const size_t kind = static_cast<size_t>(aspect * kSlopes + slope);
            hit.share /= rays;
            shares[kind] += hit.share;
            double albedo = m_albedo;
            if (albedoMap && albedoMap->height(hit.x, hit.y, albedo))
            {
                ++mapped;
                if (!(albedo >= 0.0 && albedo <= 1.0))
                {
                    message = "terrain_albedo_map holds " +
                              std::to_string(albedo) +
                              "; an albedo lies in [0, 1]";
                    return false;
                }
            }
            reflected[kind] += hit.share * albedo;
            members[kind].push_back(h);
        }
        for (size_t kind = 0; kind < members.size(); ++kind)
        {
            if (members[kind].empty())
                continue;
            if (zone.faces[kind] >= 0)
            {
                m_views.push_back(
                    {static_cast<size_t>(zone.faces[kind]), shares[kind]});
                continue;
            }
            zone.faces[kind] = static_cast<int>(m_faces.size());
            m_views.push_back({m_faces.size(), shares[kind]});
            Face face;
            face.aspect = static_cast<int>(kind) / kSlopes;
            face.slope = static_cast<int>(kind) % kSlopes;
            face.albedo =
                shares[kind] > 0.0 ? reflected[kind] / shares[kind] : m_albedo;
            double reached = 0.0;
            int next = 0;
            for (size_t h : members[kind])
            {
                reached += hits[h].share;
                while (next < kPatches &&
                       reached >= (next + 0.5) / kPatches * shares[kind])
                    face.patches[next++] =
                        scanPatch(terrain, hits[h], steps, step);
            }
            for (; next < kPatches; ++next)
                face.patches[next] = scanPatch(
                    terrain, hits[members[kind].back()], steps, step);
            face.skyView = 0.0;
            for (const Patch &patch : face.patches)
                face.skyView += patch.skyView / kPatches;
            m_faces.push_back(face);
        }
        target.viewCount = m_views.size() - target.firstView;
        return true;
    }

    /*!
     * \brief Scans the horizon of one terrain cell that stands for a rock
     *        face.
     * \param[in,out] terrain The terrain.
     * \param[in]     hit     The cell, with its normal.
     * \param[in]     steps   Steps of a scan line.
     * \param[in]     step    Length of a step, map units.
     * \returns The patch: the cell's normal, its horizon in kPatchFan map
     *          directions as the samples' horizons are found, and the
     *          share of an even sky's light that reaches it.
     */
    [[nodiscard]] static Patch scanPatch(Terrain &terrain, const Hit &hit,
                                         int steps, double step)
    {
        Patch patch;
        patch.east = hit.east;
        patch.north = hit.north;
        patch.up = hit.up;
        for (int k = 0; k < kPatchFan; ++k)
        {
            const double azimuth = 2.0 * kPi * k / kPatchFan;
            double steepest = 0.0;
            for (int i = 1; i <= steps; ++i)
            {
                const double distance = i * step;
                double height = 0.0;
                if (!terrain.height(hit.x + std::sin(azimuth) * distance,
                                    hit.y + std::cos(azimuth) * distance,
                                    height))
                    break;
                steepest = std::max(
                    steepest,
                    (height - hit.z -
                     distance * distance / (2.0 * kEarthRadius)) /
                        distance);
            }
            patch.horizon[static_cast<size_t>(k)] =
                static_cast<float>(steepest);
        }
        patch.skyView = facingSkyView(patch.east, patch.north, patch.up,
                                      patch.horizon.data());
        return patch;
    }

    /*!
     * \brief Picks the outputs to write and opens what they are written to:
     *        the tables in `output_folder` and the NetCDF file
     *        `output_file`, when they are set.
     * \param[out] message Left alone on success; the failure otherwise.
     * \returns false when `output_fields` names an output that does not
     *          exist or has no values in this run, or when a folder or file
     *          cannot be written.
     */
    [[nodiscard]] bool openFiles(std::string &message)
    {
        m_files.clear();
        m_writer.reset();
        std::vector<IdBasedOutputDouble *> usual = {
            m_shade, m_shortwaveFactor, m_elevation, m_azimuth};
        if (m_measured != Measured::None)
            usual.insert(usual.end(),
                         {m_direct, m_diffuse, m_reflected, m_incident});
        if (m_rock != Rock::None)
            usual.insert(usual.end(),
                         {m_longwaveSky, m_longwaveTerrain,
                          m_longwaveIncident, m_terrainTemperature});
        const std::vector<IdBasedOutputDouble *> fixed = {
            m_skyView, m_directFactor, m_diffuseFactor};
        std::vector<IdBasedOutputDouble *> asked;
        std::stringstream names((*m_fieldsArgument)[0]);
        std::string name;
        while (std::getline(names, name, ','))
        {
            name = trimmed(name);
            if (name.empty())
                continue;
            for (const auto &list : {usual, fixed})
                for (IdBasedOutputDouble *output : list)
                    if (output->id() == name)
                        asked.push_back(output);
            if (asked.empty() || asked.back()->id() != name)
            {
                message = "output_fields: \"" + name +
                          "\" is not an output with values in this run";
                return false;
            }
        }
        if (!openTables(asked.empty() ? usual : asked, message))
            return false;
        if (asked.empty())
            usual.insert(usual.begin(), m_skyView);
        return openMeshFile(asked.empty() ? usual : asked, message);
    }

    /*!
     * \brief Writes `targets.csv` and opens one table per output in
     *        `output_folder`, when it is set.
     *
     * Each table has a `Datetime` column as "MM/DD/YYYY HH:MM:SS" and one
     * column per target. When the terrain was sorted into rock faces,
     * `rock_faces.csv` lists those of each target: the direction they look
     * to, their steepness band, their share of the view, their own sky view
     * factor and their albedo. Existing files are replaced.
     * \param[in]  outputs The outputs to write.
     * \param[out] message Left alone on success; the failure otherwise.
     * \returns false when the folder or a file cannot be written.
     */
    [[nodiscard]] bool
    openTables(const std::vector<IdBasedOutputDouble *> &outputs,
               std::string &message)
    {
        const std::string folder = trimmed((*m_folderArgument)[0]);
        if (folder.empty())
            return true;
        std::error_code error;
        std::filesystem::create_directories(folder, error);
        std::ofstream table(std::filesystem::path(folder) / "targets.csv");
        table << "id,sample_points,latitude,longitude,"
                 "grid_convergence_degree,sky_view_factor,"
                 "mean_horizon_degree\n";
        table.precision(12);
        for (const Target &target : m_targets)
            table << target.id << ',' << target.sampleCount << ','
                  << target.latitude / kRadian << ','
                  << target.longitude / kRadian << ','
                  << target.convergence / kRadian << ',' << target.skyView
                  << ',' << target.meanHorizon / kRadian << '\n';
        if (!table)
        {
            message = "Cannot write to the output folder \"" + folder + "\"";
            return false;
        }
        if (!m_faces.empty())
        {
            std::ofstream faces(std::filesystem::path(folder) /
                                "rock_faces.csv");
            faces << "id,aspect_degree,slope_from_degree,view_share,"
                     "sky_view_factor,albedo\n";
            faces.precision(12);
            for (const Target &target : m_targets)
                for (size_t v = target.firstView;
                     v < target.firstView + target.viewCount; ++v)
                {
                    const Face &face = m_faces[m_views[v].face];
                    faces << target.id << ','
                          << face.aspect * 360 / kAspects << ','
                          << face.slope * 30 << ',' << m_views[v].share << ','
                          << face.skyView << ',' << face.albedo << '\n';
                }
        }
        for (IdBasedOutputDouble *output : outputs)
        {
            auto file = std::make_unique<std::ofstream>(
                std::filesystem::path(folder) / (output->id() + ".csv"));
            *file << "Datetime";
            for (const Target &target : m_targets)
                *file << ',' << target.id;
            *file << '\n';
            if (!*file)
            {
                message = "Cannot write \"" + output->id() +
                          ".csv\" in the output folder \"" + folder + "\"";
                return false;
            }
            m_files.emplace_back(output, std::move(file));
        }
        return true;
    }

    /*!
     * \brief Creates `output_file`, when it is set: the mesh as it was
     *        given, and a variable per output on its faces or edges.
     *
     * A targets file of lines is written as the network the lines form.
     * \param[in]  outputs The outputs to write.
     * \param[out] message Left alone on success; the failure otherwise.
     * \returns false when the targets are points, which are no mesh, or
     *          when the file cannot be written.
     */
    [[nodiscard]] bool
    openMeshFile(const std::vector<IdBasedOutputDouble *> &outputs,
                 std::string &message)
    {
        const std::string path = trimmed((*m_fileArgument)[0]);
        if (path.empty())
            return true;
        const bool areas = m_targets.front().area;
        if (!m_meshArgument->hasMesh())
            for (const Target &target : m_targets)
                if (target.vertices.size() < 2)
                {
                    message = "output_file needs a mesh or targets that are "
                              "lines; \"" +
                              target.id + "\" is a point";
                    return false;
                }
        m_writer = std::make_unique<IO::NetCDFUGRIDWriter>(
            path, m_meshArgument->hasMesh() ? m_meshArgument->mesh()
                                            : networkOf(m_targets));
        m_writer->setCoordinateUnits(m_mapUnit, m_mapUnit);
        if (areas && m_layering.layerCount() > 0)
            m_writer->setVerticalCoordinate(m_layering.interfaceSigma,
                                            m_layering.depth,
                                            m_layering.surface);
        // The names of the CF standard name table, where it has one.
        const std::map<std::string, std::string> standardNames = {
            {"shortwave_incident", "surface_downwelling_shortwave_flux_in_air"},
            {"shortwave_direct",
             "surface_direct_downwelling_shortwave_flux_in_air"},
            {"shortwave_diffuse",
             "surface_diffuse_downwelling_shortwave_flux_in_air"},
            {"longwave_incident", "surface_downwelling_longwave_flux_in_air"},
            {"solar_elevation", "solar_elevation_angle"},
            {"solar_azimuth", "solar_azimuth_angle"}};
        m_written = outputs;
        for (const IdBasedOutputDouble *output : outputs)
        {
            const std::string id = output->id();
            const auto standard = standardNames.find(id);
            const bool warm = output == m_terrainTemperature;
            const bool angle = output == m_elevation || output == m_azimuth;
            const bool share = id.ends_with("_factor");
            m_writer->addField(
                id, areas ? IO::MeshLocation::Face : IO::MeshLocation::Edge,
                share   ? "1"
                : angle ? "degree"
                : warm  ? "degree_Celsius"
                        : "W m-2",
                standard == standardNames.end() ? "" : standard->second,
                warm ? "temperature: on_scale" : "");
        }
        if (m_writer->initialize() != 0)
        {
            message = "Cannot write the output file \"" + path +
                      "\": " + m_writer->errorMessage();
            m_writer.reset();
            return false;
        }
        return true;
    }

    /*!
     * \brief Adds the current time to the tables and the NetCDF file that
     *        are open.
     * \param[out] message The failure.
     * \returns false when the NetCDF file cannot be written.
     */
    [[nodiscard]] bool record(std::string &message)
    {
        const std::string stamp = dateTimeText(m_current.julianDay());
        for (auto &[output, file] : m_files)
        {
            *file << stamp;
            for (size_t t = 0; t < m_targets.size(); ++t)
                *file << ',' << (*output)[static_cast<int>(t)];
            *file << '\n';
        }
        if (!m_writer)
            return true;
        IO::Snapshot snapshot(m_current.julianDay());
        for (IdBasedOutputDouble *output : m_written)
            if (!snapshot.capture(*output, message))
                return false;
        if (m_writer->write(snapshot) == 0)
            return true;
        message = "Cannot write the output file: " + m_writer->errorMessage();
        return false;
    }

    /*!
     * \brief Whether the sun, at a map direction and height, clears a
     *        sample's horizon.
     * \param[in] sample      The sample's index.
     * \param[in] gridAzimuth The sun from grid north through east, radians,
     *                        any turn.
     * \param[in] rise        The tangent of the sun's elevation.
     * \returns true when the sun is above the horizon between the two
     *          nearest scan directions.
     */
    [[nodiscard]] bool lit(size_t sample, double gridAzimuth,
                           double rise) const
    {
        const size_t fan = static_cast<size_t>(m_azimuths);
        return clears(&m_horizon[sample * fan], fan, gridAzimuth, rise);
    }

    /*!
     * \brief Whether the sun clears a horizon given as a fan of tangents.
     * \param[in] horizon     \p fan tangents, clockwise from grid north.
     * \param[in] fan         How many.
     * \param[in] gridAzimuth The sun from grid north through east, radians,
     *                        any turn.
     * \param[in] rise        The tangent of the sun's elevation.
     * \returns true when the sun is above the horizon between the two
     *          nearest directions of the fan.
     */
    [[nodiscard]] static bool clears(const float *horizon, size_t fan,
                                     double gridAzimuth, double rise)
    {
        double turn = gridAzimuth / (2.0 * kPi);
        turn = (turn - std::floor(turn)) * static_cast<double>(fan);
        const size_t k = static_cast<size_t>(turn) % fan;
        const double part = turn - std::floor(turn);
        return rise > horizon[k] * (1.0 - part) +
                          horizon[(k + 1) % fan] * part;
    }

    /*!
     * \brief Checks that each connected input gets one value for all targets
     *        or one for each.
     * \param[out] message The input that does not, with the two numbers.
     * \returns True when they all do.
     */
    [[nodiscard]] bool inputsFit(std::string &message) const
    {
        for (IInput *input : inputs())
        {
            if (!input->provider())
                continue;
            const auto shape = input->provider()->shape();
            const int64_t count = shape.empty() ? 1 : shape[0];
            if (count == 1 || count == static_cast<int64_t>(m_targets.size()))
                continue;
            message = input->id() + " gets " + std::to_string(count) +
                      " values for " + std::to_string(m_targets.size()) +
                      " targets; it takes one for all or one for each";
            return false;
        }
        return true;
    }

    /*!
     * \brief The value an input holds for a target.
     * \param[in] input A connected input.
     * \param[in] index The target.
     * \returns Its value for the target; a provider with one value gives
     *          that value to every target.
     */
    [[nodiscard]] static double given(Input1DDouble *input, int index)
    {
        const auto shape = input->provider()->shape();
        return (*input)[shape.size() == 1 && shape[0] == 1 ? 0 : index];
    }

    /*!
     * \brief The longwave a target's rock faces send out as black bodies,
     *        averaged by their shares of the view.
     * \param[in] target A target that sees at least one face.
     * \returns W/m2.
     */
    [[nodiscard]] double rockGlow(const Target &target) const
    {
        double glow = 0.0, share = 0.0;
        for (size_t v = target.firstView;
             v < target.firstView + target.viewCount; ++v)
        {
            glow += m_views[v].share * kStefan *
                    std::pow(m_faces[m_views[v].face].surface, 4);
            share += m_views[v].share;
        }
        return glow / share;
    }

    /*!
     * \brief The longwave the sky sends down to open ground at a target.
     * \param[in] index The target.
     * \param[in] air   Air temperature there, K.
     * \returns `longwave_above` when it is connected, else the longwave of
     *          a sky with the target's humidity and cloud, W/m2. Cloud
     *          covers its share of the sky with a black body at air
     *          temperature (Crawford and Duchon 1999).
     */
    [[nodiscard]] double skyGlow(int index, double air) const
    {
        if (m_longwaveAbove->provider())
            return given(m_longwaveAbove, index);
        const double clear = m_sky->emissivity(
            m_skyCoefficient,
            m_sky->humid ? vaporPressure(air, given(m_humidity, index)) : 0.0,
            air);
        const double covered = std::clamp(
            m_cloud->provider() ? given(m_cloud, index) : 0.0, 0.0, 1.0);
        return (covered + (1.0 - covered) * clear) * kStefan *
               std::pow(air, 4);
    }

    /*!
     * \brief Moves the temperatures of one rock face on by a time step.
     *
     * The surface has no heat of its own: what it takes up, less what it
     * radiates and passes to the air, flows into the first layer. The
     * radiation is taken as a straight line in the surface temperature
     * about its last value. The layers below exchange heat by conduction,
     * with none through the bottom, and are solved together for the end
     * of the step.
     * \param[in,out] face     The face.
     * \param[in]     absorbed Shortwave and longwave the surface takes up,
     *                         W/m2.
     * \param[in]     air      Air temperature, K.
     * \param[in]     exchange Heat passed to the air per degree, W/m2/K.
     */
    void warm(Face &face, double absorbed, double air, double exchange) const
    {
        const double emitted =
            m_emissivity * kStefan * std::pow(face.surface, 3);
        const double loss = exchange + 4.0 * emitted;
        // The temperature the surface would take with no rock behind it.
        const double pull =
            (absorbed + exchange * air + 3.0 * emitted * face.surface) /
            loss;
        const double skin = 2.0 * m_conductivity / m_layers[0];
        const double inward = skin * loss / (skin + loss);

        std::array<double, kRockLayers> below{}, diagonal{}, above{},
            right{};
        for (int i = 0; i < kRockLayers; ++i)
        {
            const double store =
                m_density * m_capacity * m_layers[i] / m_timeStep;
            diagonal[i] = store;
            right[i] = store * face.temperature[i];
        }
        for (int i = 0; i + 1 < kRockLayers; ++i)
        {
            const double link =
                m_conductivity / (0.5 * (m_layers[i] + m_layers[i + 1]));
            diagonal[i] += link;
            diagonal[i + 1] += link;
            above[i] = -link;
            below[i + 1] = -link;
        }
        diagonal[0] += inward;
        right[0] += inward * pull;
        for (int i = 1; i < kRockLayers; ++i)
        {
            const double factor = below[i] / diagonal[i - 1];
            diagonal[i] -= factor * above[i - 1];
            right[i] -= factor * right[i - 1];
        }
        face.temperature[kRockLayers - 1] =
            right[kRockLayers - 1] / diagonal[kRockLayers - 1];
        for (int i = kRockLayers - 2; i >= 0; --i)
            face.temperature[i] =
                (right[i] - above[i] * face.temperature[i + 1]) / diagonal[i];
        face.surface =
            (loss * pull + skin * face.temperature[0]) / (loss + skin);
    }

    //! \returns How many sun positions are tried inside a time step.
    [[nodiscard]] int parts() const
    {
        return std::max(
            1, static_cast<int>(std::ceil(m_timeStep / m_substep - 1e-9)));
    }

    /*!
     * \brief The middle of a part of the time step centered on a time.
     * \param[in] utc  The time, a Julian day in universal time.
     * \param[in] part Counted from 0, below parts().
     * \returns The time as a Julian day in universal time.
     */
    [[nodiscard]] double middleOf(double utc, int part) const
    {
        return utc +
               ((part + 0.5) / parts() - 0.5) * m_timeStep / 86400.0;
    }

    /*!
     * \brief The sunshine on a target in the time step centered on a time.
     *
     * The step is cut into equal parts no longer than `time_substep`; the
     * sun is placed at the middle of each part. The direct factor weights
     * each part by the sine of the sun's elevation there, which is how much
     * direct light a level surface would get.
     * \param[in] index    The target.
     * \param[in] utc      The time, a Julian day in universal time.
     * \param[in] measured The shade-free shortwave there, W/m2; NaN when it
     *                     is not given.
     * \param[in] diffuse  Its measured diffuse part, W/m2; NaN when it is not
     *                     given.
     * \returns The sunshine.
     */
    [[nodiscard]] Light lightOn(int index, double utc, double measured,
                                double diffuse) const
    {
        const Target &target = m_targets[static_cast<size_t>(index)];
        Light light;
        light.measured = measured;
        double arrived = 0.0, distance = 1.0;
        for (int p = 0; p < parts(); ++p)
        {
            const Sun sun = sunPosition(middleOf(utc, p), target.latitude,
                                        target.longitude);
            distance = sun.distance;
            if (sun.elevation <= 0.0)
                continue;
            const double up = std::sin(sun.elevation);
            const double rise = std::tan(sun.elevation);
            size_t open = 0;
            for (size_t s = target.firstSample;
                 s < target.firstSample + target.sampleCount; ++s)
                open += lit(s, sun.azimuth - target.convergence, rise) ? 1 : 0;
            // The share first: it is then exactly 1 where every point is lit.
            arrived += up * (static_cast<double>(open) /
                             static_cast<double>(target.sampleCount));
            light.sine += up;
        }
        light.direct = light.sine > 0.0 ? arrived / light.sine : 0.0;
        light.sine /= parts();
        if (light.sine >= kLowSun)
        {
            const double clearness =
                m_measured == Measured::None
                    ? kClearSkyClearness
                    : std::max(measured, 0.0) /
                          (kSolarConstant * distance * light.sine);
            light.diffuseShare =
                std::isfinite(diffuse) && measured > 0.0
                    ? std::clamp(diffuse / measured, 0.0, 1.0)
                    : m_diffuseModel->share(clearness, light.sine);
            // Never stronger than the sun above the air.
            const double beam =
                std::min(1.0 - light.diffuseShare, 1.0 / clearness);
            if (m_ring)
                light.ring = beam * clearness;
            light.beam = (beam + light.diffuseShare * light.ring) / light.sine;
        }
        return light;
    }

    /*!
     * \brief Works out the shortwave that reaches each rock face of a zone
     *        in the time step centered on a time.
     *
     * A face receives the direct beam and the diffuse light from round the
     * sun at the angle they meet the face (none where the terrain hides the
     * sun from it) and the other diffuse light through its own sky view.
     * Through the rest of its view comes what other rock reflects: with
     * `uniform`, `terrain_albedo` of the shade-free shortwave; with
     * `lit_rock`, the mean of what the faces in the view of the zone's
     * viewer send out, which itself counts the light that went back and
     * forth between them.
     * \param[in,out] zone The zone.
     * \param[in]     utc  The time, a Julian day in universal time.
     */
    void lightRock(Zone &zone, double utc)
    {
        const Target &target = m_targets[zone.target];
        const Light &light = m_light[zone.target];
        for (int f : zone.faces)
            if (f >= 0)
                m_faces[static_cast<size_t>(f)].light = 0.0;
        for (int p = 0; p < parts(); ++p)
        {
            const Sun sun = sunPosition(middleOf(utc, p), target.latitude,
                                        target.longitude);
            if (sun.elevation <= 0.0)
                continue;
            const double gridAzimuth = sun.azimuth - target.convergence;
            const double level = std::cos(sun.elevation);
            const double toEast = level * std::sin(gridAzimuth);
            const double toNorth = level * std::cos(gridAzimuth);
            const double up = std::sin(sun.elevation);
            const double rise = std::tan(sun.elevation);
            for (int f : zone.faces)
            {
                if (f < 0)
                    continue;
                Face &face = m_faces[static_cast<size_t>(f)];
                for (const Patch &patch : face.patches)
                {
                    const double cosine = patch.east * toEast +
                                          patch.north * toNorth +
                                          patch.up * up;
                    if (cosine > 0.0 &&
                        clears(patch.horizon.data(), kPatchFan, gridAzimuth,
                               rise))
                        face.light +=
                            light.beam * cosine / (parts() * kPatches);
                }
            }
        }

        for (int f : zone.faces)
            if (f >= 0)
                m_faces[static_cast<size_t>(f)].light +=
                    light.diffuseShare * (1.0 - light.ring) *
                    m_faces[static_cast<size_t>(f)].skyView;

        zone.shine = m_albedo;
        if (!m_litRock)
            return;
        // What the rock sends, S = mean of a (E + (1 - v) S) over the faces
        // in view, solved for S: E the light of sun and sky, v the sky view.
        double first = 0.0, returned = 0.0, share = 0.0;
        const Target &viewer = m_targets[zone.viewer];
        for (size_t v = viewer.firstView;
             v < viewer.firstView + viewer.viewCount; ++v)
        {
            const Face &face = m_faces[m_views[v].face];
            first += m_views[v].share * face.albedo * face.light;
            returned += m_views[v].share * face.albedo * (1.0 - face.skyView);
            share += m_views[v].share;
        }
        zone.shine = share > 0.0 ? first / (share - returned) : 0.0;
    }

    /*!
     * \brief The shortwave the terrain reflects to a target.
     * \param[in] target The target, with its zone lit for this time.
     * \returns Its share of the shade-free shortwave.
     */
    [[nodiscard]] double reflectedTo(const Target &target) const
    {
        if (!m_litRock)
            return m_albedo * (1.0 - target.skyView);
        double sum = 0.0;
        for (size_t v = target.firstView;
             v < target.firstView + target.viewCount; ++v)
        {
            const Face &face = m_faces[m_views[v].face];
            sum += m_views[v].share * face.albedo *
                   (face.light +
                    (1.0 - face.skyView) * m_zones[target.zone].shine);
        }
        return sum;
    }

    /*!
     * \brief Moves the rock of a zone on by a time step.
     *
     * Each rock face takes up the shortwave that lightRock() found and that
     * it does not reflect, the sky's longwave through its own sky view, and
     * through the rest of its view the longwave of the other rock the
     * zone's viewer sees; it loses heat by its own radiation and to the
     * air, `rock_air_exchange` + `rock_wind_exchange` x wind W/m2/K. The
     * first time after prepare() that has an air temperature only sets the
     * rock to it. A gap in the weather leaves the rock as it was.
     * \param[in,out] zone The zone, lit for this time.
     */
    void heatRock(Zone &zone)
    {
        const double measured = m_light[zone.target].measured;
        const int index = static_cast<int>(zone.target);
        const double air = given(m_airTemperature, index) + kKelvin;
        if (!zone.started)
        {
            zone.started = zone.known = std::isfinite(air);
            for (int f : zone.faces)
                if (f >= 0 && zone.started)
                {
                    m_faces[static_cast<size_t>(f)].temperature.fill(air);
                    m_faces[static_cast<size_t>(f)].surface = air;
                }
            return;
        }

        const double exchange =
            m_airExchange +
            m_windExchange * (m_wind->provider()
                                  ? std::max(given(m_wind, index), 0.0)
                                  : 0.0);
        const double dome = skyGlow(index, air);
        const double glow = rockGlow(m_targets[zone.viewer]);
        zone.known = true;
        for (int f : zone.faces)
        {
            if (f < 0)
                continue;
            Face &face = m_faces[static_cast<size_t>(f)];
            const double absorbed =
                (1.0 - face.albedo) * measured *
                    (face.light + (1.0 - face.skyView) * zone.shine) +
                m_emissivity * (face.skyView * dome +
                                (1.0 - face.skyView) * glow);
            if (std::isfinite(absorbed + air + exchange))
                warm(face, absorbed, air, exchange);
            else
                zone.known = false;
        }
    }

    /*!
     * \brief Fills every output for the current time.
     *
     * First the sunshine on every target, then the light on the rock of
     * every zone and its temperature, then the outputs. With longwave, the
     * sky sends its longwave through the open share of the view and the
     * rock through the rest: each rock face its own, and what it does not
     * take up of the longwave that reaches it.
     */
    void compute()
    {
        const double now = m_current.julianDay();
        const double utc = now - m_utcOffset / 24.0;
        const double series = m_measured == Measured::Series
                                  ? m_seriesArgument->getInterpolatedValue(now)
                                  : kNaN;
        const bool split = m_diffuseAbove->provider() != nullptr;
        const int count = static_cast<int>(m_targets.size());
        m_light.resize(m_targets.size());
        for (int t = 0; t < count; ++t)
            m_light[static_cast<size_t>(t)] =
                lightOn(t, utc,
                        m_measured == Measured::Input
                            ? given(m_shortwaveAbove, t)
                            : series,
                        split ? given(m_diffuseAbove, t) : kNaN);
        for (Zone &zone : m_zones)
        {
            lightRock(zone, utc);
            if (m_rock == Rock::Balance)
                heatRock(zone);
        }

        for (int index = 0; index < count; ++index)
        {
            const Target &target = m_targets[static_cast<size_t>(index)];
            const Light &light = m_light[static_cast<size_t>(index)];
            const double measured = light.measured;
            const double reflected = reflectedTo(target);
            const double diffuse = light.ring * light.direct +
                                   (1.0 - light.ring) * target.skyView;
            const double factor = (1.0 - light.diffuseShare) * light.direct +
                                  light.diffuseShare * diffuse + reflected;
            const Sun sun =
                sunPosition(utc, target.latitude, target.longitude);
            (*m_skyView)[index] = target.skyView;
            (*m_diffuseFactor)[index] = diffuse;
            (*m_directFactor)[index] = light.direct;
            (*m_shade)[index] = 1.0 - light.direct;
            (*m_shortwaveFactor)[index] = factor;
            (*m_direct)[index] =
                measured * (1.0 - light.diffuseShare) * light.direct;
            (*m_diffuse)[index] = measured * light.diffuseShare * diffuse;
            (*m_reflected)[index] = measured * reflected;
            (*m_incident)[index] = measured * factor;
            (*m_elevation)[index] = sun.elevation / kRadian;
            (*m_azimuth)[index] = sun.azimuth / kRadian;

            double fromSky = kNaN, fromRock = kNaN, rock = kNaN;
            if (m_rock != Rock::None)
            {
                const double air = given(m_airTemperature, index) + kKelvin;
                const double dome = skyGlow(index, air);
                fromSky = target.skyView * dome;
                if (m_rock == Rock::Air || target.viewCount == 0)
                {
                    rock = air;
                    fromRock = (1.0 - target.skyView) * m_emissivity *
                               kStefan * std::pow(air, 4);
                }
                else if (m_zones[target.zone].known)
                {
                    const double glow = rockGlow(target);
                    rock = std::pow(glow / kStefan, 0.25);
                    fromRock = 0.0;
                    for (size_t v = target.firstView;
                         v < target.firstView + target.viewCount; ++v)
                    {
                        const Face &face = m_faces[m_views[v].face];
                        fromRock +=
                            m_views[v].share *
                            (m_emissivity * kStefan *
                                 std::pow(face.surface, 4) +
                             (1.0 - m_emissivity) *
                                 (face.skyView * dome +
                                  (1.0 - face.skyView) * glow));
                    }
                }
            }
            (*m_longwaveSky)[index] = fromSky;
            (*m_longwaveTerrain)[index] = fromRock;
            (*m_longwaveIncident)[index] = fromSky + fromRock;
            (*m_terrainTemperature)[index] = rock - kKelvin;
        }
    }

    //! Where the measured shortwave comes from.
    enum class Measured { None, Input, Series };
    //! How the longwave of the rock is found: not at all, with the rock at
    //! air temperature, or with the rock's own temperature.
    enum class Rock { None, Air, Balance };

    //! The one dimension of the arguments.
    Dimension m_scalarDimension{"scalar", "Single value"};
    //! The dimension of the inputs: one value per target.
    Dimension m_targetDimension{"targets", "Targets"};
    //! The time dimension of `shortwave_above_series`.
    Dimension m_timeDimension{"time", "Time"};
    std::unique_ptr<Quantity> m_text;   //!< Unitless quantity of the text arguments.
    std::unique_ptr<Quantity> m_number; //!< Unitless quantity of the numeric arguments.
    std::unique_ptr<Quantity> m_count;  //!< Unitless quantity of the whole-number arguments.
    std::unique_ptr<Quantity> m_factor; //!< Unitless quantity of the factor outputs.
    std::unique_ptr<Quality> m_diffuseQuality; //!< The choices of `diffuse_model`.
    std::unique_ptr<Quality> m_diffuseSkyQuality; //!< The choices of `diffuse_sky`.
    std::unique_ptr<Quality> m_rockQuality;    //!< The choices of `rock_temperature`.
    std::unique_ptr<Quality> m_reflectionQuality; //!< The choices of `terrain_reflection`.
    std::unique_ptr<Quality> m_skyQuality;     //!< The choices of `sky_longwave_model`.
    std::unique_ptr<Unit> m_temperatureUnit;   //!< degC.
    std::unique_ptr<Quantity> m_temperature;   //!< A temperature in degC.
    std::unique_ptr<Unit> m_percentUnit;       //!< Percent.
    std::unique_ptr<Quantity> m_percent;       //!< Relative humidity in percent.
    std::unique_ptr<Unit> m_speedUnit;         //!< m/s.
    std::unique_ptr<Quantity> m_speed;         //!< Wind speed in m/s.
    std::unique_ptr<Quantity> m_share;         //!< Unitless quantity of `cloud_cover`.
    std::unique_ptr<Quantity> m_longwave;      //!< Longwave in W/m2.
    std::unique_ptr<Unit> m_fluxUnit;   //!< W/m2.
    std::unique_ptr<Quantity> m_flux;   //!< Shortwave in W/m2.
    std::unique_ptr<Unit> m_angleUnit;  //!< Degree.
    std::unique_ptr<Quantity> m_angle;  //!< An angle in degrees.

    // The arguments; registered with the base class, never deleted.
    RasterArgument *m_terrainArgument = nullptr;     //!< `terrain`.
    SDK::Spatial::PolyhedralSurfaceArgument *m_meshArgument = nullptr; //!< `mesh`.
    Argument1DString *m_targetsArgument = nullptr;   //!< `targets`.
    Argument1DString *m_startArgument = nullptr;     //!< `start_time`.
    Argument1DString *m_endArgument = nullptr;       //!< `end_time`.
    Argument1DDouble *m_timeStepArgument = nullptr;  //!< `time_step`.
    Argument1DDouble *m_substepArgument = nullptr;   //!< `time_substep`.
    Argument1DDouble *m_utcOffsetArgument = nullptr; //!< `utc_offset`.
    Argument1DDouble *m_latitudeArgument = nullptr;  //!< `latitude`.
    Argument1DDouble *m_longitudeArgument = nullptr; //!< `longitude`.
    Argument1DDouble *m_widthArgument = nullptr;     //!< `edge_width`.
    Argument1DDouble *m_levelArgument = nullptr;     //!< `water_level`.
    Argument1DDouble *m_spacingArgument = nullptr;   //!< `sample_spacing`.
    Argument1DInt *m_crossArgument = nullptr;        //!< `cross_samples`.
    Argument1DInt *m_azimuthArgument = nullptr;      //!< `azimuth_count`.
    Argument1DDouble *m_searchArgument = nullptr;    //!< `search_distance`.
    Argument1DString *m_diffuseArgument = nullptr;   //!< `diffuse_model`.
    Argument1DString *m_diffuseSkyArgument = nullptr; //!< `diffuse_sky`.
    Argument1DString *m_reflectionArgument = nullptr; //!< `terrain_reflection`.
    Argument1DDouble *m_albedoArgument = nullptr;    //!< `terrain_albedo`.
    RasterArgument *m_albedoMapArgument = nullptr;   //!< `terrain_albedo_map`.
    Argument1DString *m_skyArgument = nullptr;       //!< `sky_longwave_model`.
    Argument1DDouble *m_skyCoefficientArgument = nullptr; //!< `sky_emissivity_coefficient`.
    Argument1DString *m_rockArgument = nullptr;      //!< `rock_temperature`.
    Argument1DDouble *m_emissivityArgument = nullptr;   //!< `rock_emissivity`.
    Argument1DDouble *m_conductivityArgument = nullptr; //!< `rock_conductivity`.
    Argument1DDouble *m_densityArgument = nullptr;      //!< `rock_density`.
    Argument1DDouble *m_capacityArgument = nullptr;     //!< `rock_heat_capacity`.
    Argument1DDouble *m_airExchangeArgument = nullptr;  //!< `rock_air_exchange`.
    Argument1DDouble *m_windExchangeArgument = nullptr; //!< `rock_wind_exchange`.
    Argument1DDouble *m_zoneArgument = nullptr;         //!< `rock_zone_size`.
    SDK::Temporal::TimeSeriesArgumentDouble *m_seriesArgument = nullptr; //!< `shortwave_above_series`.
    Argument1DString *m_folderArgument = nullptr;    //!< `output_folder`.
    Argument1DString *m_fileArgument = nullptr;      //!< `output_file`.
    Argument1DString *m_fieldsArgument = nullptr;    //!< `output_fields`.

    // The exchange items; registered with the base class, never deleted.
    Input1DDouble *m_shortwaveAbove = nullptr;   //!< `shortwave_above`.
    Input1DDouble *m_diffuseAbove = nullptr;     //!< `diffuse_above`.
    Input1DDouble *m_airTemperature = nullptr;   //!< `air_temperature`.
    Input1DDouble *m_humidity = nullptr;         //!< `relative_humidity`.
    Input1DDouble *m_wind = nullptr;             //!< `wind_speed`.
    Input1DDouble *m_cloud = nullptr;            //!< `cloud_cover`.
    Input1DDouble *m_longwaveAbove = nullptr;    //!< `longwave_above`.
    IdBasedOutputDouble *m_skyView = nullptr;         //!< `sky_view_factor`.
    IdBasedOutputDouble *m_shade = nullptr;           //!< `shade_factor`.
    IdBasedOutputDouble *m_directFactor = nullptr;    //!< `direct_factor`.
    IdBasedOutputDouble *m_diffuseFactor = nullptr;   //!< `diffuse_factor`.
    IdBasedOutputDouble *m_shortwaveFactor = nullptr; //!< `shortwave_factor`.
    IdBasedOutputDouble *m_direct = nullptr;          //!< `shortwave_direct`.
    IdBasedOutputDouble *m_diffuse = nullptr;         //!< `shortwave_diffuse`.
    IdBasedOutputDouble *m_reflected = nullptr;       //!< `shortwave_reflected`.
    IdBasedOutputDouble *m_incident = nullptr;        //!< `shortwave_incident`.
    IdBasedOutputDouble *m_elevation = nullptr;       //!< `solar_elevation`.
    IdBasedOutputDouble *m_azimuth = nullptr;         //!< `solar_azimuth`.
    IdBasedOutputDouble *m_longwaveSky = nullptr;        //!< `longwave_sky`.
    IdBasedOutputDouble *m_longwaveTerrain = nullptr;    //!< `longwave_terrain`.
    IdBasedOutputDouble *m_longwaveIncident = nullptr;   //!< `longwave_incident`.
    IdBasedOutputDouble *m_terrainTemperature = nullptr; //!< `terrain_temperature`.

    // The latched arguments.
    double m_start = 0.0;      //!< `start_time`, Julian day on the model's clock.
    double m_end = 0.0;        //!< `end_time`, Julian day on the model's clock.
    double m_timeStep = 900.0; //!< `time_step`, s.
    double m_substep = 300.0;  //!< `time_substep`, s.
    double m_utcOffset = kNaN; //!< `utc_offset`, h.
    double m_spacing = 100.0;  //!< `sample_spacing`.
    int m_cross = 3;           //!< `cross_samples`.
    int m_azimuths = 360;      //!< `azimuth_count`.
    double m_search = 10000.0; //!< `search_distance`.
    bool m_litRock = true;     //!< `terrain_reflection` is lit_rock.
    const DiffuseModel *m_diffuseModel = nullptr; //!< `diffuse_model`.
    bool m_ring = true;        //!< `diffuse_sky` is `ring`.
    double m_albedo = 0.2;     //!< `terrain_albedo`.
    const SkyFormula *m_sky = &kSkyFormulas[0]; //!< `sky_longwave_model`.
    double m_skyCoefficient = kSkyFormulas[0].coefficient; //!< Its first number.
    bool m_rockByBalance = true;   //!< `rock_temperature` is energy_balance.
    double m_emissivity = 0.92;    //!< `rock_emissivity`.
    double m_conductivity = 2.5;   //!< `rock_conductivity`, W/m/K.
    double m_density = 2500.0;     //!< `rock_density`, kg/m3.
    double m_capacity = 800.0;     //!< `rock_heat_capacity`, J/kg/K.
    double m_airExchange = 5.7;    //!< `rock_air_exchange`, W/m2/K.
    double m_windExchange = 3.8;   //!< `rock_wind_exchange`, W/m2/K per m/s.
    double m_level = kNaN;         //!< `water_level`; NaN when not given.
    double m_zoneSize = 0.0;       //!< `rock_zone_size`.

    std::vector<Target> m_targets; //!< In the order of the mesh or the targets file.
    std::vector<Sample> m_samples; //!< Of all targets, target after target.
    //! Tangent of the horizon angle, 0 or more: `azimuth_count` values per
    //! sample, clockwise from grid north.
    std::vector<float> m_horizon;
    Measured m_measured = Measured::None; //!< Decided by prepare().
    Rock m_rock = Rock::None;             //!< Decided by prepare().
    std::vector<Light> m_light; //!< On every target, for the current time.
    std::vector<Zone> m_zones; //!< Empty unless rock faces are needed.
    std::vector<Face> m_faces; //!< Of all zones.
    std::vector<View> m_views; //!< Of all targets, target after target.
    std::array<double, kRockLayers> m_layers{}; //!< Layer thicknesses, m.

    long m_steps = 0; //!< Time steps from `start_time` to `end_time`.
    long m_step = 0;  //!< Time steps taken since prepare().
    SDK::Temporal::TimeData m_current{"Current time", 0.0};        //!< The time the outputs hold.
    SDK::Temporal::TimeSpan m_period{"Simulation period", 0.0, 0.0}; //!< `start_time` to `end_time`.
    //! The open tables of `output_folder`, each with the output it records.
    std::vector<
        std::pair<IdBasedOutputDouble *, std::unique_ptr<std::ofstream>>>
        m_files;
    std::unique_ptr<IO::NetCDFUGRIDWriter> m_writer; //!< The open `output_file`.
    std::vector<IdBasedOutputDouble *> m_written;    //!< What it records.
    IO::VerticalCoordinate m_layering; //!< The layers of the file `mesh` came from; empty without.
    std::string m_mapUnit; //!< CF's name for the unit of the map; empty when it is not known.
};

/*!
 * \brief Metadata for TerrainRadiationComponent, and the factory for its
 *        instances.
 *
 * Published by HYDROCOUPLE_DECLARE_COMPONENT; the library owns it.
 * Component info ID `terrainradiation.component`, caption
 * "Terrain Radiation", version 0.5.0, tags Provider and Radiation.
 */
class TerrainRadiationComponentInfo : public AbstractModelComponentInfo
{
  public:
    //! Sets the ID, caption, description, developer, version and tags.
    TerrainRadiationComponentInfo()
      : AbstractModelComponentInfo("terrainradiation.component")
    {
        setCaption("Terrain Radiation");
        setDescription(
            "Shade factors, sky view factors, scaled shortwave, and longwave "
            "from the sky and from sun-warmed rock, for targets under "
            "terrain (a river in a canyon, a lake under cliffs), from a "
            "terrain raster, the sun's position and the weather.");
        setDeveloper("HydroCouple");
        setVersion(TERRAINRADIATION_VERSION);
        setTags({"Provider", "Radiation"});
    }

    /*!
     * \brief Creates a new instance in the Created state.
     * \returns An instance with ID
     *          `terrainradiation.instance`, owned by
     *          the caller, who destroys it before the library is unloaded.
     */
    std::unique_ptr<IModelComponent> createComponentInstance() override
    {
        return std::make_unique<TerrainRadiationComponent>(
            "terrainradiation.instance");
    }
};

} // namespace

HYDROCOUPLE_DECLARE_COMPONENT(TerrainRadiationComponentInfo)
