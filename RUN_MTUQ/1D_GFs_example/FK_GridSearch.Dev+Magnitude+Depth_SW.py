#!/usr/bin/env python

import os
import numpy as np
import argparse

from mtuq import read, open_db, download_greens_tensors
from mtuq.event import Origin
from mtuq.graphics import plot_data_greens1, plot_misfit_depth, plot_misfit_dc, plot_beachball, plot_misfit_lune,\
    plot_variance_reduction_lune, plot_variance_reduction_dc
from mtuq.grid import DeviatoricGridSemiregular
from mtuq.grid_search import grid_search
from mtuq.misfit.waveform import Misfit, calculate_norm_data
from mtuq.process_data import ProcessData
from mtuq.util import fullpath, merge_dicts, save_json
from mtuq.util.cap import parse_station_codes, Trapezoid

class Header:
    def __init__(self,station,component,time_shift,cc):
        self.station = station
        self.component = component
        self.time_shift = time_shift
        self.cc = cc

def parse_args():

    parser = argparse.ArgumentParser(
    description="Input event info run MTUQ",
    formatter_class=argparse.RawTextHelpFormatter,
                                     )

    #parser.add_argument("-mdir",type=str,help="Main dir: -mdir /Users/felix/Documents/INVESTIGACION/2_FEB_JUL_2022/IRIS_WORKSHOP/MTUQ_INVERSIONS/FK_VS_1D_CUBIC_MESH/gs_mtuq")
    parser.add_argument("-event",type=str,help="event (event directory must be in main dir): -event 20140823183304000 ")
    parser.add_argument("-evla",type=str,help="Event latitude: -evla 64.68 ")
    parser.add_argument("-evlo",type=str,help="Event longitude: -evla -98.2 ")
    parser.add_argument("-evdp",type=str,help="Event depth in km (min/max/delta): -evdp 10.0/50.0/1.0")
    parser.add_argument("-mw",type=str,help="Event magnitude (min/max/delta): -mw 4.7/5.0/0.1")
    parser.add_argument("-time", type=str,help="Earthquake origin time: -time 2014-08-25T16:19:03.00000Z")
    parser.add_argument("-np", type=int,help="Number of points per axis: -np 10")
    parser.add_argument("-fb",type=str,help="Frequency band for filtering data in seconds: -fb 15-33")
    parser.add_argument("-wl",type=str,help="Window length in seconds: -wl 200")
   
    return parser.parse_args()

def _getattr(trace, name, *args):
    if len(args)==1:
        if not hasattr(trace, 'attrs'):
            return args[0]
        else:
            return getattr(trace.attrs, name, args[0])
    elif len(args)==0:
        return getattr(trace.attrs, name)
    else:
        raise TypeError("Wrong number of arguments")
    
def get_headerinfo(data,greens,misfit,stations,origin,source):
    #data_bw,data_sw,greens_bw,greens_sw,misfit_bw,misfit_sw,stations,best_origin,best_mt

    synthetics = misfit.collect_synthetics(data, greens.select(origin), source)

    header_info = []

    for _i in range(len(stations)):
        stream_dat = data[_i]
        stream_syn = synthetics[_i] 

        for dat in stream_dat:
            component = dat.stats.channel[-1].upper()
            try:
                syn = stream_syn.select(component=component)[0]
            except:
                warn('Missing component, skipping...')
                continue

            time_shift = 0.
            time_shift += _getattr(syn, 'time_shift', np.nan)
            time_shift += _getattr(dat, 'static_time_shift', 0)

            s = syn.data
            d = dat.data
            # display maximum cross-correlation coefficient
            Ns = np.dot(s,s)**0.5
            Nd = np.dot(d,d)**0.5

            if Ns*Nd > 0.:
                max_cc = np.correlate(s, d, 'valid').max()
                max_cc /= (Ns*Nd)
            else:
                max_cc = np.nan
                
            header_info.append(Header(stations[_i]['station'],component,np.round(time_shift,2),np.round(max_cc,2)))
            print('{},{}: {} {}'.format(stations[_i]['station'],component,np.round(time_shift,2),np.round(max_cc,2)))

    return(header_info)

def wrap_up(ts_list,cc_list,station):
    total_ts = np.round(np.nansum(np.abs(ts_list))/(ts_list.size - np.count_nonzero(np.isnan(ts_list))),2)
    total_cc = np.round(np.nansum(cc_list)/(cc_list.size - np.count_nonzero(np.isnan(cc_list))),2)
            
    line = '{} {} {} {} {} {} {} {} {}'.format(station,ts_list[0],ts_list[1],ts_list[2],total_ts,cc_list[0],cc_list[1],cc_list[2],total_cc)
    return(line)

def write_headers(header_info,event_id,type):
    open_header_file=open('{}DEV+Z_header_info_{}.txt'.format(event_id,type),'w')

    open_header_file.write('STATIONS  ts_Z ts_R ts_T abs_av_shift cc_Z cc_R cc_T av_cc\n')

    init_stat = header_info[0].station
    ts_list = np.array([np.nan,np.nan,np.nan])
    cc_list = np.array([np.nan,np.nan,np.nan])

    for i in range(len(header_info)):

        if header_info[i].station != init_stat:

            line = wrap_up(ts_list,cc_list,init_stat)
            open_header_file.write(line+'\n')
            print(line)

            ts_list = np.array([np.nan,np.nan,np.nan])
            cc_list = np.array([np.nan,np.nan,np.nan])

            init_stat = header_info[i].station

        if header_info[i].station == init_stat:
            if header_info[i].component == 'Z':
                ts_list[0] = header_info[i].time_shift
                cc_list[0] = header_info[i].cc

            if header_info[i].component == 'R':
                ts_list[1] = header_info[i].time_shift
                cc_list[1] = header_info[i].cc

            if header_info[i].component == 'T':
                ts_list[2] = header_info[i].time_shift
                cc_list[2] = header_info[i].cc

            if i == len(header_info)-1:
                line = wrap_up(ts_list,cc_list,header_info[i].station)
                open_header_file.write(line)
                print(line)

if __name__=='__main__':
    #
    # Carries out grid search over source orientation, magnitude, and depth
    #   
    # USAGE
    #   mpirun -n <NPROC> python GridSearch.DoubleCouple+Magnitude+Depth.py
    #
    # For simpler examples, see SerialGridSearch.DoubleCouple.py or
    # GridSearch.FullMomentTensor.py
    #   

    #
    # We will investigate the source process of an Mw~4 earthquake using data
    # from a regional seismic array
    #

    param = parse_args()
    print(param.event)
    mdir = os.getcwd()

    #MAKE THE DIRECTORY STRUCTURE
    #SOLUTIONS/SOLUTIONS_IRAN_COMPREHENSIVE/FK_GF/DATA_TESTS/20250620174913/DEV/29_ppa/SW/15-33/Z_MW/7_7_1/4.9_4.9_0.1/
    min_mag = float(param.mw.split('/')[0])
    max_mag = float(param.mw.split('/')[1])
    delta_mag = float(param.mw.split('/')[2])
    min_depth = float(param.evdp.split('/')[0])
    max_depth = float(param.evdp.split('/')[1])
    delta_depth = float(param.evdp.split('/')[2])
    ppa = param.np
    T_min = float(param.fb.split('-')[0])
    T_max = float(param.fb.split('-')[1]) 
    solution_dir = f'{mdir}/SOLUTIONS/SOLUTIONS_IRAN_COMPREHENSIVE/FK_GF/DATA_TESTS/{param.event}/DEV/{ppa}_ppa/SW/{T_min}-{T_max}/Z_MW/{min_depth}_{max_depth}_{delta_depth}/{min_mag}_{max_mag}_{delta_mag}/'
    command_mtuq = 'mpirun -np 16 python FK_GridSearch.Dev+Magnitude+Depth_SW.py -event {} -evla {} -evlo {} -evdp {}/{}/{} -mw {}/{}/{} -time {} -np {} -fb {} -wl {}'.format(
        param.event, param.evla, param.evlo, 
        min_depth, max_depth, delta_depth,
        min_mag, max_mag, delta_mag,
        param.time, param.np, param.fb, param.wl)

    #path_data=    fullpath('data/examples/20090407201255351/*.[zrt]')
    #path_weights= fullpath('data/examples/20090407201255351/weights.dat')
    #event_id=     '20090407201255351'
    #model=        'ak135'

    path_data=    fullpath('{}/{}/*.[zrt]'.format(mdir,param.event))
    path_weights= fullpath('{}/{}/weights.dat'.format(mdir,param.event))
    event_id=     '{}'.format(param.event)
    #model=        'ir'
    model = 'iran_ak135'

    #db = open_db('{}/greens/ir'.format(mdir),format='FK')
    db = open_db('{}/ir_GF_merge/ir'.format(mdir),format='FK')

    #
    # Body and surface wave measurements will be made separately
    #

    #freqs_bw = param.fb.split('/')[0].split('-')
    freqs_sw = param.fb.split('-')
    #wl_bw = float(param.wl.split('/')[0])
    wl_sw = float(param.wl)

    process_sw = ProcessData(
        filter_type='Bandpass',
        freq_min=1/float(freqs_sw[1]),
        freq_max=1/float(freqs_sw[0]),
        pick_type='FK_metadata',
        FK_database='{}/ir_GF_merge/ir'.format(mdir),
        window_type='surface_wave',
        window_length=wl_sw,
        capuaf_file=path_weights,
        )

    #
    # For our objective function, we will use a sum of body and surface wave
    # contributions
    #

    misfit_sw = Misfit(
        norm='L2',
        time_shift_min=-10.,
        time_shift_max=+10.,
        time_shift_groups=['ZR','T'],
        )

    #
    # User-supplied weights control how much each station contributes to the
    # objective function
    #

    station_id_list = parse_station_codes(path_weights)

    #
    # We will search over a range of locations about the catalog origin
    #
    mw_min = float(param.mw.split('/')[0])
    mw_max = float(param.mw.split('/')[1])
    mw_delta = float(param.mw.split('/')[2])

    magnitudes=np.arange(mw_min,mw_max+mw_delta,mw_delta)

    depth_min = float(param.evdp.split('/')[0])
    depth_max = float(param.evdp.split('/')[1])
    delta_depth =  float(param.evdp.split('/')[2])

    prem_depths = np.arange(depth_min*1000,(depth_max+delta_depth)*1000,delta_depth*1000)

    depths=[]

    for d in prem_depths:
        if d < 1000 or d > 49000:
            pass
        else:
            depths.append(d) 
    
    depths = np.array(depths)

    catalog_origin = Origin({
        'time': '{}'.format(param.time),
        'latitude': param.evla,
        'longitude': param.evlo,
        'depth_in_m': np.average(depths),
        })

    origins = []
    for depth in depths:
        origins += [catalog_origin.copy()]
        setattr(origins[-1], 'depth_in_m', depth)

    #
    # Next, we specify the moment tensor grid and source-time function
    #

    #magnitudes = np.array(
    #     # moment magnitude (Mw)
    #    [4.3, 4.4, 4.5,     
    #     4.6, 4.7, 4.8]) 

    grid = DeviatoricGridSemiregular(
        npts_per_axis=param.np,
        magnitudes=magnitudes)

    wavelet = Trapezoid(
        magnitude=np.average(magnitudes))

    from mpi4py import MPI
    comm = MPI.COMM_WORLD

    #
    # The main I/O work starts now
    #

    if comm.rank==0:
        print('Reading data...\n')
        data = read(path_data, format='sac', 
            event_id=event_id,
            station_id_list=station_id_list,
            tags=['units:cm', 'type:velocity']) 

        data.sort_by_distance()
        stations = data.get_stations()

        print('Processing data...\n')
        data_sw = data.map(process_sw)

        print('Reading Greens functions...\n')
        greens = db.get_greens_tensors(stations,origins)

        print('Processing Greens functions...\n')
        greens.convolve(wavelet)
        greens_sw = greens.map(process_sw)

    else:
        stations = None
        data_sw = None
        greens_sw = None

    stations = comm.bcast(stations, root=0)
    data_sw = comm.bcast(data_sw, root=0)
    greens_sw = comm.bcast(greens_sw, root=0)

    #
    # The main computational work starts now
    #

    if comm.rank==0:
        print('Evaluating surface wave misfit...\n')

    results_sw = grid_search(
        data_sw, greens_sw, misfit_sw, origins, grid)

    if comm.rank==0:

        results = results_sw

        #
        # Collect information about best-fitting source
        #

        origin_idx = results.origin_idxmin()
        best_origin = origins[origin_idx]

        source_idx = results.source_idxmin()
        best_mt = grid.get(source_idx)

        # dictionary of lune parameters
        lune_dict = grid.get_dict(source_idx)

        # dictionary of Mij parameters
        mt_dict = best_mt.as_dict()

        merged_dict = merge_dicts(
            mt_dict, lune_dict, {'M0': best_mt.moment()},
            {'Mw': best_mt.magnitude()}, best_origin)

        #
        # Generate figures and save results
        #

        print('Generating figures...\n')

        plot_data_greens1(event_id+'DEV+Z_waveforms.pdf',
            data_sw, greens_sw, process_sw, 
            misfit_sw, stations, best_origin, best_mt, lune_dict)

        if len(depths) > 1:
            plot_misfit_depth(event_id+'DEV+Z_misfit_depth.pdf', results, origins,
                title=event_id)

            plot_misfit_depth(event_id+'DEV+Z_misfit_depth_tradeoffs.pdf', results, origins,
                show_tradeoffs=True, show_magnitudes=True, title=event_id)

        plot_beachball(event_id+'DEV+Z_beachball.pdf',
            best_mt, stations, best_origin, taup_model=model)

        print('Saving results...\n')

        header_info_sw = get_headerinfo(data_sw,greens_sw,misfit_sw,stations,best_origin,best_mt)
        type = 'sw'
        write_headers(header_info_sw,event_id,type)   

        # save best-fitting source
        save_json(event_id+'DEV+Z_solution.json', merged_dict)

        # save origins
        origins_dict = {_i: origin 
            for _i,origin in enumerate(origins)}

        save_json(event_id+'DEV+Z_origins.json', origins_dict)

        # save misfit surface
        results.save(event_id+'DEV+Z_misfit.nc')

        plot_misfit_lune(event_id+'DEV+Z_misfit.pdf', results)
        plot_misfit_lune(event_id+'DEV+Z_misfit_mt.pdf', results, show_mt=True)
        plot_misfit_lune(event_id+'DEV+Z_misfit_tradeoff.pdf', results, show_tradeoffs=True)
        plot_misfit_dc(event_id+'DEV+Z_DC_misfit.pdf', results)

        norm_sw = calculate_norm_data(data_sw, misfit_sw.norm, ['Z', 'R', 'T'])
        plot_variance_reduction_lune(event_id+'DEV+Z_variance_reduction.pdf',results,norm_sw,colorbar_label='Variance reduction (percent)',show_mt=True)
        plot_variance_reduction_dc(event_id+'DEV+Z_DC_variance_reduction.pdf',results,norm_sw,colorbar_label='Variance reduction (percent)')

        print('Saving files in directory: {}'.format(solution_dir))
        if not os.path.exists(solution_dir):
            os.makedirs(solution_dir)
        os.system('mv {}* {}'.format(event_id+'DEV+Z_',solution_dir))

        #Write the command used to run this script
        with open(f'{solution_dir}/command_mtuq.txt', 'w') as f:
            f.write(command_mtuq)

        print('\nFinished\n')