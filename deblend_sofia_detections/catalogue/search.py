

from deblend_sofia_detections.support.errors import InputError
from deblend_sofia_detections.support.table_functions import check_table_length,\
    read_manual_table, combine_tables, copy_table_header
from deblend_sofia_detections.support.support_functions import convertRADEC,\
    isquantity, get_nan_for_dtype,calculate_projected_distance,close_variables,\
    get_channel_width,get_ned_requested_metadata
from deblend_sofia_detections.support.logging import print_log
from deblend_sofia_detections.support.constants import C,rest_HI

from astropy.io import fits
from astropy.table import QTable,Table,vstack
from datetime import datetime
import astropy.units as u
import copy
import numpy as np
import warnings

import pickle

def find_counterpart(cfg,source,header_info, sysrange=None, table_source='NED',
                     spectroscopic=True):
    
    if table_source.upper() == 'NED':
        if cfg.internal.ned_table == 'none':
            print_log(cfg, f'No cached NED table found. Please run the download_catalogue function first.', case=['verbose'])
            return QTable()
        with open(f'{cfg.internal.ned_table}', 'rb') as tmp:
            search_table = pickle.load(tmp)
    elif table_source.upper() == 'SIMBAD':
        if cfg.internal.simbad_table == 'none':
            print_log(cfg, f'No cached SIMBAD table found. Please run the download_catalogue function first.', case=['verbose'])
            return QTable()
        with open(f'{cfg.internal.simbad_table}', 'rb') as tmp:
            search_table = pickle.load(tmp)
    elif table_source.upper() == 'MANUAL':
        if cfg.input.manual_input_tables[0] is None:
            return  QTable()
        search_table = read_manual_table(cfg)
    else:
        raise InputError(
            f'Unknown table source {table_source}. '
            'Please use NED, SIMBAD or MANUAL.'
        )

    if check_table_length(search_table) == 0:
        return QTable()

    prefix = 'sofia_' if 'sofia_ra' in source.colnames else ''
    coordinates = [source[f'{prefix}ra'], source[f'{prefix}dec']]
    vsys, radius = set_search_radius(
        cfg,
        source,
        header_info,
        sysrange,
        counterpart_region=cfg.input.counterpart_region,
    )

    search_table = sort_on_distance(
        cfg,
        search_table,
        coordinates,
        vsys,
        header_info=header_info,
        spectroscopic=spectroscopic,
    )
    if len(search_table) > 0:
        velocity_text = search_table['Velocity Diff'][0].to(u.km/u.s)
        print_log(
            cfg,
            f'''Searching for {table_source} counterpart for {source[f'{prefix}id']}
Search a radius {radius.to(u.arcsec)} around {", ".join(convertRADEC(cfg, coordinates[0].value, coordinates[1].value))}
The nearest target is {search_table['Object Name'][0]} at a distance of {search_table["Spatial Diff"][0].to(u.arcsec)}
And the velocity difference is {velocity_text} to vsys {vsys}''',
            case=['verbose', 'screen'],
        )

    search_table = search_table[0:200]
    for s_diff, v_diff in zip(
            search_table['Spatial Diff'], search_table['Velocity Diff']):
        if spectroscopic and (np.isnan(v_diff) or v_diff > sysrange):
            search_table.remove_row(
                np.where(search_table['Spatial Diff'] == s_diff)[0][0]
            )
            continue
        if s_diff > radius.to(u.arcsec):
            search_table.remove_row(
                np.where(search_table['Spatial Diff'] == s_diff)[0][0]
            )

    if check_table_length(search_table) == 0:
        return QTable()
    if np.isnan(search_table['Velocity Diff'][0]):
        if search_table['Spatial Diff'][0] > 2. * radius.to(u.arcsec):
            return QTable()
    elif (search_table['Spatial Diff'][0] > 2. * radius.to(u.arcsec) or
          search_table['Velocity Diff'][0] > sysrange):
        return QTable()
    return search_table


def find_dr10_counterpart(cfg, source, header_info, catalogue_table):
    """Find the nearest pre-selected DR10 optical counterpart by position."""
    if catalogue_table is None:
        catalogue_table = QTable(
            names=("Name", "RA", "DEC", "type", "flux_g"),
            dtype=("U80", float, float, "U8", float),
            units=(None, u.deg, u.deg, None, None),
        )
    search_table = copy.deepcopy(catalogue_table)
    if len(search_table) == 0:
        for name, unit in (
            ("Spatial Diff", u.deg),
            ("Velocity Diff", u.km / u.s),
            ("Combined Diff", u.dimensionless_unscaled),
        ):
            if name not in search_table.colnames:
                search_table[name] = []
                search_table[name].unit = unit
        return search_table

    coordinate_prefix = "sofia_" if "sofia_ra" in source.colnames else ""
    coordinates = [
        source[f"{coordinate_prefix}ra"],
        source[f"{coordinate_prefix}dec"],
    ]
    _, radius = set_search_radius(
        cfg,
        source,
        header_info,
        counterpart_region=getattr(
            cfg.general, 'counterpart_region', 'Beam'
        ),
    )
    search_table = sort_on_distance(
        cfg,
        search_table,
        coordinates,
        None,
        spectroscopic=False,
    )
    if search_table["Spatial Diff"][0] > 2.0 * radius.to(u.deg):
        search_table.remove_rows(slice(0, len(search_table)))
    return search_table
   



def search_counter_part(cfg,source,sofia_directory= './',
        basename=None,query ='NED',insource=None,wide_search=False,
        automatic_catalogue=None):
    '''Look for the optical counterpart of the source'''
    if isinstance(source, (Table, QTable)):
        source = source[0]
    inid = source['id'] if 'id' in source.colnames else source['sofia_id']
    
    print_log(cfg,f'Searching in {query} to find a counterpart for {basename} with id {inid}',
        case=['verbose'])
   
    input_dir = f'{sofia_directory}/{basename}_cubelets'
    with fits.open(
            f'{input_dir}/{basename}_{inid}_cube.fits',
            output_verify='warn') as cube:
        cube_header = cube[0].header.copy()
    cdelt1 = abs(float(cube_header['CDELT1']))
    cdelt2 = abs(float(cube_header.get('CDELT2', cdelt1)))
    header_info = {
        'BMAJ': float(cube_header['BMAJ']) * u.deg,
        'pixelsize': float(np.mean([cdelt1, cdelt2])) * u.deg,
    }
   
    # first try a spectroscopic match
    query_upper = query.upper()
    if query_upper in ['INTERNET','SIMBAD','NED']:
        header_info['channel_width'] = get_channel_width(
            cube_header, velocity=True
        )
        ned_table = QTable()
        simbad_table = QTable()
        if query_upper in ['INTERNET', 'NED']:
            ned_table = find_counterpart(
                cfg,
                source,
                header_info,
                sysrange=150. * u.km / u.s,
                table_source='NED',
            )
        if query_upper in ['INTERNET', 'SIMBAD']:
            simbad_table = find_counterpart(
                cfg,
                source,
                header_info,
                sysrange=150. * u.km / u.s,
                table_source='SIMBAD',
            )
        if len(ned_table) > 0 and len(simbad_table) > 0:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                spectroscopic_table = vstack([ned_table, simbad_table])
            prefix = 'sofia_' if 'sofia_ra' in source.colnames else ''
            vsys, _ = set_search_radius(
                cfg,
                source,
                header_info,
                150. * u.km / u.s,
                counterpart_region=cfg.input.counterpart_region,
            )
            spectroscopic_table = sort_on_distance(
                cfg,
                spectroscopic_table,
                [source[f'{prefix}ra'], source[f'{prefix}dec']],
                vsys,
                header_info=header_info,
            )
        elif len(ned_table) > 0:
            spectroscopic_table = ned_table
        elif len(simbad_table) > 0:
            spectroscopic_table = simbad_table
        else:
            spectroscopic_table = QTable()
        search_id = 'INTERNET'
        confirmation_column = 'INTERNET_spectroscopic'
        pref = 'sofia_' if 'sofia_id' in source.colnames else ''
    elif query_upper == 'MANUAL':
        spectroscopic_table = find_counterpart(cfg,source, header_info,
            sysrange=150.*u.km/u.s,table_source='MANUAL',
            spectroscopic=cfg.input.spectroscopic_manual_counterparts)
        search_id = 'Manual'
        confirmation_column = 'Manual_spectroscopic'
        pref = 'sofia_'
    elif query_upper == 'DR10':
        spectroscopic_table = find_dr10_counterpart(
            cfg, source, header_info, automatic_catalogue
        )
        search_id = 'DR10'
        confirmation_column = 'DR10_counterpart'
        pref = 'sofia_'
    else:
        raise InputError(f"Unknown counterpart catalogue query: {query}")
    if check_table_length(spectroscopic_table) > 0:
        new_table = spectroscopic_table[0:1]
        final_row = combine_tables(
            new_table,
            source,
            column_indicators=[search_id, insource],
        )
        if query_upper == 'DR10':
            confirmed = True
        else:
            confirmed = not np.isnan(new_table['Velocity Diff'][0])
        final_row[confirmation_column] = confirmed
    else:
        #Producing a same size empty table
        print_log(cfg,f'We found no {search_id} counterpart for {source[pref+"id"]}', 
            case=['verbose'])
        #if query.upper() == 'INTERNET':
        requested_columns, requested_dtypes, requested_units = \
                get_ned_requested_metadata(include_extra=True)
        
        if query_upper == 'MANUAL':
            if cfg.input.manual_input_tables[0] is None:
                manual_table = QTable(names=['Object Name'],dtype=['str'])
            else:
                manual_table = read_manual_table(cfg,need_velocity=True)
           
            # Add the difference columns 
            add_units = [u.deg, u.km/u.s, u.dimensionless_unscaled]
            for i,col in enumerate(['Spatial Diff','Velocity Diff','Combined Diff']):
                if col not in manual_table.colnames:
                    manual_table.add_column(np.nan,name=col)
                    manual_table[col].unit = add_units[i]
            requested_columns = []
            requested_dtypes = []
            requested_units = []
            for col in manual_table.colnames:
                requested_columns.append(col)
                requested_dtypes.append(manual_table[col].dtype)
                requested_units.append(manual_table[col].unit)
        elif query_upper == 'DR10':
            requested_columns = []
            requested_dtypes = []
            requested_units = []
            for col in spectroscopic_table.colnames:
                requested_columns.append(col)
                requested_dtypes.append(spectroscopic_table[col].dtype)
                requested_units.append(spectroscopic_table[col].unit)
        requested_values = []
        for dt in requested_dtypes:
            requested_values.append(get_nan_for_dtype(dt))    
        dummy_table = QTable(names=requested_columns \
            ,dtype=requested_dtypes,units = requested_units)
        dummy_table.add_row(requested_values)
        final_row = combine_tables(dummy_table,source,column_indicators=[search_id,insource])
        final_row[confirmation_column] = False
    # We always want to return a table, even if it is empty, so we check if the final row is a table and if not we return the dummy table
    if not isinstance(final_row, (QTable,Table)):
        raise InputError(f'We expected a table but got {type(final_row)}')
    return final_row



def set_search_radius(cfg,source,header_info,sysrange=None,
        counterpart_region = 'Beam',wide_search = False):
    vsys = None
    pref = ''
    for col in source.colnames:
            if 'sofia_' in col.lower():
                pref = 'sofia_'
    if not sysrange is None:
        vsys = source[pref+'v_sofia'].to(u.km/u.s) #systemic in km/s



    # If we have velocity information we can do a 3 times wider area        
    radius = header_info['BMAJ']/2.

    # but we need to check it doesn't becaome to big for small sources
      

    if counterpart_region.lower() in ['beam']:
        
        pass
        
    elif counterpart_region.lower() in ['3beam']:
        radius = header_info['BMAJ']*3./2.
        
    elif counterpart_region.lower() in ['box']:
        radius = np.nanmax([np.nanmax([source[pref+'x'].value-source[pref+'x_min'].value,\
                         source[pref+'x_max'].value-source[pref+'x'].value,
                         source[pref+'y'].value-source[pref+'y_min'].value,
                         source[pref+'y_max'].value-source[pref+'y'].value
                         ])*header_info['pixelsize'],float(radius.value)])*u.deg
    elif counterpart_region.lower() in ['ellipse']:
        if f'{pref}ell_maj' in source.colnames:
            print_log(cfg,f'''This is the values from sofia
ell_maj = {source[f'{pref}ell_maj'].to(u.deg).value}, radius = {radius.to(u.deg).value}''',case=['debug'])
            radius = np.nanmax([float(source[f'{pref}ell_maj'].to(u.deg).value*0.1),
                                float(radius.to(u.deg).value)])*u.deg
            
    elif counterpart_region.lower() in ['full_ellipse']:
        #for the full elipse we do not allow a wider area with velocity information
        if f'{pref}ell_maj' in source.colnames:
            radius = np.nanmax([float(source[f'{pref}ell_maj'].to(u.deg).value),
                                float(radius.to(u.deg).value)])*u.deg
    else:
        raise InputError(f'We dont know what to do with {counterpart_region} for counterpart_region')
    if wide_search and counterpart_region.lower() not in ['full_ellipse','box']:
        radius *= 5.
    if f'{pref}ell_maj' in source.colnames:
        if radius > source[f'{pref}ell_maj'].to(u.deg):
            print_log(cfg,f'Reducing the search radius to the ellipse major axis {source[f"{pref}ell_maj"]}',
                case=['verbose'])
            radius = float(source[f'{pref}ell_maj'].to(u.deg).value)*u.deg
    
    return vsys, radius



''' Sort our table based on catalogue name'''
def sort_by_name(table):
   # The order we prefer things in 
    preferred_order = [['NGC'], ['UGC','ESO'], ['M']]
    new_table = copy_table_header(  table,)
   
    # add the rows to our table  based on the preferred order
    for names in preferred_order:
        for row in table:
            row_name = row['Object Name']
            for identifier in names:
                if row_name[:len(identifier)].upper() == identifier:
                    if len(identifier) == 1:
                        if not row_name[len(identifier):].isdigit():
                            continue
                    new_table.add_row(row)
    #Attach all final objects that did not have a preffered order
    selected_objects = [x['Object Name'] for x in new_table]
    for row in table:
        if row['Object Name'] not in selected_objects:
            new_table.add_row(row)

    return new_table            

'''Sort the table by distance'''
def sort_on_distance(cfg, table_in, coordinates, vsys, 
        header_info = None, weights = [1.,1.],spectroscopic=True):
    # this stupid table is not ordered so get names, types ra and dec 
    # and sort on distance
    if vsys is None and spectroscopic:
        print_log(cfg,
            f'No systemic velocity found for {table_in["Object Name"][0]}. This is a logical error',
            case=['main'])
        raise InputError(f'No systemic velocity found for {table_in["Object Name"][0]}. This is a logical error')


    only_sort =False
    for x in table_in.colnames:
        if x in ['Spatial Diff']:
            if vsys is None:
                only_sort = True
        elif x in ['Combined Diff']:
            if vsys is not None and not np.isnan(table_in[x][0]):
                only_sort = True
       
    table = copy.deepcopy(table_in)
    if not only_sort:
        print_log(cfg,f'Before sorting: {table_in[0]}',case=['verbose'])
        print_log(cfg,f'This the table type {type(table_in)}',case=['debug'])      
        if np.all(np.array(weights) == 1.) and not header_info is None:
            weights = [header_info['pixelsize'], 
                       header_info['channel_width']]
            
        print_log(cfg,f'Using weights {weights}',case=['debug'])
        if spectroscopic:
            #throw all entries that have velocity nan out of the table, as we cannot use them for the distance calculation
            table = table[~np.isnan(table['Velocity'])]
        # Do not apply the weights to the spatial distance or velocity differences 
        # as they are used a actual physical thresholds 
       
        table['Spatial Diff'] = calculate_projected_distance([table['RA'],table['DEC']],
            coordinates,no_PA = True)
        
   
        if not vsys is None:
            velocities = table['Velocity'].to(u.km/u.s)
           
            if not isquantity(vsys):
                raise InputError(f'vsys is not a quantity but {type(vsys)}')
            
            vsys = vsys.to(u.km/u.s)
           
            table['Velocity Diff'] = [abs(vsys-z)\
                for z in velocities]

            table['Combined Diff']= [float(np.sqrt(((x/weights[1]).decompose()**2
                +(y/weights[0]).decompose()**2))) for x,y in\
                zip(table['Velocity Diff'],table['Spatial Diff'])]
        else:
            table['Velocity Diff'] = [float('NaN') for x in table['Spatial Diff']]\
                * u.km/u.s
            table['Combined Diff'] = [float('NaN') for x in table['Spatial Diff']]\
                * u.dimensionless_unscaled
       
    if not spectroscopic:    
        table.sort('Spatial Diff')
    else:
        table.sort('Combined Diff')
    print_log(cfg,f'After sorting:\n {table}',case=['verbose'])
        
    return table
           
