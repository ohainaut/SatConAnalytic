#!/usr/bin/env python3
''' SatConAnalytic 

Plot a map of the Earth, with the number of observable satellites above  a given elevation.

Overplot a possible realization of the satellites position.

'''

import hashlib
from tempfile import TemporaryDirectory
from zipfile import BadZipFile
import logging
import argparse

import numpy as np
import matplotlib
matplotlib.use('Agg')  # to avoid Xdisplay issues in remote
import matplotlib.pyplot as plt
from pathlib import Path

import SatConAnalytic.conan as caLib
import SatConAnalytic.constants as constants
import SatConAnalytic.utils as utLib


log = logging.getLogger('satcon')
log.setLevel(logging.DEBUG)  
for logger_name in ("matplotlib", "matplotlib.pyplot", "matplotlib.font_manager", "matplotlib.backends"):
    logging.getLogger(logger_name).setLevel(logging.WARNING)


#---------------------------------------------------------------------------
def create_argument_parser():
    """Create and return the argument parser"""
    #--- command line arguments
    parser = argparse.ArgumentParser(description='''Satellite constellations: Map of the Earth showing the number of satellites visible from each point''')
    
    elLim = np.array([60.,30.,20., 10.,0.])
    choices=[f'{e:.0f}' for e in elLim]

    parser.add_argument('-a','--sunAlpha', default=0.,
                    help="Sun: longitude of the Sun [deg]")


    parser.add_argument('-d','--deltaSun', default=-20.,
                    help="Sun: Declination of the Sun [deg]")

    parser.add_argument('-C','--constellations', 
                    default='SLOWGWAK',
                        help="Constellation code (or meta-code); list for a list.")
    parser.add_argument('--constFile', default="constellations.json",
                        help="Constellation: Which constellation file to use (default: constellations.json)")
    
    parser.add_argument('--log', action='store_true',
                        help="log scale")

    parser.add_argument('--dots', action='store_true',
                        help="Plot: Plot the satellite dots")


    parser.add_argument('-e','--elevCut', 
                    default="30",
                    choices=choices,
                    help="Observatory: Elevation cut-off")
    parser.add_argument('--pdf', action='store_true',
                        help="OUTPUT: output file in pdf (default is png)")



    return parser

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
def count_grid(shells, latitudes, ground_step, sky_step, sun_dec, limits):
    """Return Sun elevation and expected counts indexed by HA, latitude, cutoff.

    Hour angles run from 0 to 180 degrees inclusive. The other half follows
    by reflection. Cutoffs must be decreasing and end at zero.
    """
    half = round(180 / ground_step)
    if not np.isclose(half * ground_step, 180):
        raise ValueError("ground_step must divide 180 degrees")
    limits = np.asarray(limits, dtype=float)
    if limits[-1] != 0 or np.any(np.diff(limits) >= 0):
        raise ValueError("Use decreasing elevation limits ending at zero")
    hours = np.arange(half + 1) * ground_step
    sun_el = caLib.radec2elev(hours[:, None], sun_dec, np.asarray(latitudes))
    counts = np.zeros((*sun_el.shape, len(limits)))
    # Keep both azimuth endpoints to match the original integrateSat quadrature.
    sky = caLib.fill_AzEl(sky_step).reshape(2, -1)
    area = caLib.surface_El(sky[1], sky_step)
    bands = np.searchsorted(-limits, -sky[1])
    sin_sun = np.sin(np.radians(sun_dec))
    cos_sun = np.cos(np.radians(sun_dec))
    radius = constants.earthRadius
    period = 2 * half
    stride = period + 1
    # Shells at the same altitude share distance, projection and shadow.
    by_altitude = {}
    for shell in shells:
        by_altitude.setdefault(shell.alt, []).append(shell)

    for column, latitude in enumerate(latitudes):
        night = sun_el[:, column] < 0
        if not night.any():
            continue
        changes = np.zeros((len(limits), stride))
        for altitude, group in by_altitude.items():
            alpha, delta, distance, incidence = caLib.AltAz2Delta(latitude, altitude, sky)
            density = np.zeros_like(delta)
            for shell in group:
                density += caLib.satNumDensity_0(delta, shell.inc, shell.totSat)
            valid = density > 0
            if not valid.any():
                continue
            r = radius + altitude
            weight = density[valid] * area[valid] * (distance[valid] / r)**2 / incidence[valid]
            latitude_rad = np.radians(delta[valid])
            # Cylindrical shadow: illuminated iff cos(HA + alpha) >= boundary.
            boundary = (-np.sqrt(1 - (radius / r)**2) - sin_sun * np.sin(latitude_rad)) / (
                cos_sun * np.cos(latitude_rad))
            band = bands[valid]
            always = boundary <= -1
            changes[:, 0] += np.bincount(band[always], weights=weight[always],
                                         minlength=len(limits))
            partial = (boundary > -1) & (boundary <= 1)
            center = -alpha[valid][partial] / ground_step
            width = np.degrees(np.arccos(boundary[partial])) / ground_step
            # Include grazing rays. Split wrapped intervals at the zero meridian.
            first = np.ceil(center - width - 1e-10).astype(int)
            stop = np.floor(center + width + 1e-10).astype(int) + 1
            offset = band[partial] * stride
            weights = weight[partial]
            wraps = first // period != stop // period
            changes[:, 0] += np.bincount(band[partial][wraps], weights=weights[wraps],
                                         minlength=len(limits))
            for indices, sign in ((first, 1), (stop, -1)):
                events = np.bincount(offset + indices % period, weights=weights,
                                     minlength=changes.size)
                changes += sign * events.reshape(changes.shape)

        # First integrate along longitude, then from zenith down through the bands.
        row = changes[:, :half + 1].cumsum(axis=1).cumsum(axis=0).T
        row[np.abs(row) < 1e-9] = 0
        counts[night, column] = row[night]
    return sun_el, counts


def cached_grid(directory, shells, latitudes, ground_step, sky_step, sun_dec, limits):
    """Cache all cuts together, independent of plotting options and Sun longitude."""
    geometry = [(float(s.alt), float(s.inc), float(s.totSat)) for s in shells]
    key = repr((geometry, latitudes.tolist(), ground_step, sky_step, sun_dec,
                limits.tolist(), constants.earthRadius)).encode()
    digest = hashlib.sha256(key).hexdigest()[:24]
    path = directory / f'intervals-v1-{digest}.npz'
    shape = (round(180 / ground_step) + 1, len(latitudes))
    if path.exists():
        try:
            with np.load(path, allow_pickle=False) as data:
                sun, counts = data['sun'], data['counts']
            if sun.shape == shape and counts.shape == (*shape, len(limits)):
                log.info('Using %s', path)
                return sun, counts
        except (OSError, ValueError, KeyError, EOFError, BadZipFile):
            log.warning('Rebuilding unreadable cache %s', path)

    sun, counts = count_grid(shells, latitudes, ground_step, sky_step, sun_dec, limits)
    with TemporaryDirectory(dir=directory) as tmp:
        pending = Path(tmp) / path.name
        np.savez(pending, sun=sun, counts=counts)
        pending.replace(path)
    return sun, counts


def main(args=None):
    from mpl_toolkits.basemap import Basemap
    import SatConAnalytic.constellations as constLib

    """Main function to run the Earth map plotting"""

    #===== CONFIG ===========================================================
    # elevation limits [deg], must be decreasing
    elLim = np.array([60.,30.,20., 10.,0.])

    # resolution for the scanning of the Earth [deg]
    #  1: ideal;   10: fast; 30: debug
    groundStep = 2. # [deg]

    # resolution for the scanning of the sky [deg]
    # 1: production, slow;  3 ok-ish debug; 5-30: quick-and-dirty debug
    skyStep = 2.

    #----- Parse arguments
    parser = create_argument_parser()
    if args is None:
        myargs = parser.parse_args()
    else:
        myargs = parser.parse_args(args)

    if myargs.pdf :
        myargs.outputformat = ".pdf"
    else:
        myargs.outputformat = ".png"
        


    # Sun
    sunAlpha = 0. # for computation, the sun is always on RA=0.
    sunDelta = float(myargs.deltaSun)


    # create a grid on the Earth
    Lat        = np.arange( (-90. +groundStep), 90., groundStep)
    Long       = np.arange( 0., 180.5, groundStep)
            # ONLY half the longitudes - this is symmetric

    # CONSTELLATIONS
    #===========================================================================
    log.info('=====CONSTELLATIONS==================================')
    CONSTELLATIONS = constLib.findConstellations(myargs.constellations, constFile=myargs.constFile)  # constellationS object

    log.debug(f'Found constellations:\n{CONSTELLATIONS.ToC}')
    log.info(f'Constellations: {CONSTELLATIONS.totSat} satellites in {CONSTELLATIONS.totShells} shells.')

    directory = Path(f"MAP_{myargs.constellations}_{int(sunDelta)}")
    directory.mkdir(parents=True, exist_ok=True)
    fillSunElev, fillSatCount = cached_grid(
        directory, CONSTELLATIONS.shells, Lat, groundStep, skyStep, sunDelta, elLim)

    # Preserve the original midnight-centred longitude convention. Wrap only
    # unique meridians, then close the plot at +180 without a duplicated centre.
    plotLong = np.arange(-180., 180. + groundStep / 2, groundStep)
    fillPlotLat, fillPlotLong = np.meshgrid(Lat, plotLong)
    half = len(Long) - 1
    shift = int((float(myargs.sunAlpha) % 360) / groundStep + 0.5)
    index = np.abs((np.arange(len(plotLong)) - shift + half) % (2 * half) - half)
    fillPlotSunElev = fillSunElev[index]
    fillPlotSatCount = fillSatCount[index]

    # which elevation cutoff to plot
    elevCut = list(elLim).index(  float(myargs.elevCut))

    # select the observable satellite count above elevation cutoff
    plotIt = fillPlotSatCount[:,:,elevCut]


    # log scale
    if myargs.log:
        plotIt = np.log10( plotIt + 0.1) # +1 to avoid log(0)

    # Flag points in day-time 
    plotIt[ fillPlotSunElev > 0.] = -1.

    # PLOT
    log.info('====PLOT================================')

    m = Basemap(projection='cyl',
                llcrnrlat=-90,urcrnrlat=90,
                llcrnrlon=-180,urcrnrlon=180,
                resolution='c')

    # convert long,lat to x,y; not critical for "cyl"
    xpt,ypt = m(fillPlotLong,fillPlotLat) 

    # Plot satellite counts
    if 1:
        log.info('Plotting satellite contours...')
        mymax = max(float(np.amax(plotIt)), 0.0)
        levels = np.linspace(-1.,mymax,100)
        cmap = 'inferno'
        cs = plt.contourf(xpt,ypt,plotIt, 
                        levels=levels,
                        cmap=cmap,
                        extend='neither')


        # beautify color bar
        cbar = m.colorbar(cs,location='bottom',pad="5%")
        lower = -1. if myargs.log else 0.
        clevels = np.linspace(lower, mymax, 9) if mymax > lower else [lower]
        tick_counts = 10.**np.asarray(clevels) - 0.1 if myargs.log else clevels
        clabel = [f'{max(0., value):.3g}' for value in tick_counts]

        cbar.set_ticks(clevels)
        cbar.set_ticklabels(clabel)
        cbar.set_label(f'Number of Sat above {elLim[elevCut]:.0f}'+u'$^o$ elevation')


    # Sun
    if 1:
        for myElevMin, myAlpha  in zip([-18., -12., -6., 0.], [.2,.2,.2,.2]):
            m.contourf( xpt, ypt, fillPlotSunElev, 
                        levels=[myElevMin,90.],
                        colors='royalblue',
                        alpha=myAlpha)
        csun = m.contour(xpt, ypt,fillPlotSunElev, 
                    levels=[-18.,-12.,-6.,0],
                    linewidths=[1.,1.,1.,2.], 
                    linestyles='solid', 
                    colors='k')
        lsun = plt.clabel(csun, fmt='%.0f$^o$')
        plt.scatter(180., sunDelta, marker='*', s=200, color='yellow', edgecolor='k', zorder=10)
        plt.scatter(-180., sunDelta, marker='*', s=200, color='yellow', edgecolor='k', zorder=10, label='Sun')


    # Discrete satellites
    if myargs.dots:
        from astropy.table import vstack
        import SatConAnalytic.satDots as satDots
        log.info('Plotting satellite dots...')
        SAT =  vstack(
            [ myShell.orbitalElementsTable() for myShell in CONSTELLATIONS.shells]
        )
        SAT["anomr"] = satDots.propagateTimeAnom(SAT["anom0"], SAT["omega"], 1.234) # 1.234: randomish time
        SAT["noder"] = satDots.propagateTimeNode(SAT["node0"], 1.234)
        SAT["latr"],SAT["longr"] = satDots.elementsToLongLat(SAT["noder"], SAT["inc"], SAT["anomr"])
        SAT["xg"],SAT["yg"],SAT["zg"]   = satDots.LongLatToGeoXYZ(SAT["alt"], SAT['latr'], SAT["longr"])
        SAT["bIlluminated"] = satDots.illuminatedSat(SAT["xg"],SAT["yg"],SAT["zg"], sunAlpha, sunDelta)

        SAT["longr"] = SAT["longr"] -np.pi
        SAT["xPt"], SAT["yPt"]  = m(np.degrees(SAT["longr"]), np.degrees(SAT["latr"] ))
        m.scatter(SAT["xPt"], SAT["yPt"], c=SAT["bIlluminated"] , 
                cmap='YlOrRd_r',marker='.', s=1, alpha=0.25)


    m.drawcoastlines(linewidth=0.5, color='g')# Sun and twilights
    m.drawparallels( np.arange(-80,81,20), color='g', linewidth=0.5)

    constellation_name = "".join(CONSTELLATIONS.name.splitlines())
    title = (f'Constellation: {constellation_name} '+
             f'({CONSTELLATIONS.totSat:.0f} sat.)'+
             r' - Sun: $\delta=$'+f'{sunDelta:.0f}'+u'$^o$')
    plt.title(title)



    plt.savefig(directory / f'satObs_{myargs.elevCut}{myargs.outputformat}')
    plt.savefig( 'w.png')
    print(f'Figure in {directory}/satObs_{myargs.elevCut}{myargs.outputformat}')



if __name__ == "__main__":

    utLib.init_logger(log)
    log.info('===EarthMap===')


    main()
