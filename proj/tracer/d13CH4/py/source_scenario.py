#!/usr/bin/python

def select_scenario(name=None):
    # define default scenario
    if name == None or name == 'default': name = 'optim'

    if name == 'enriched':
	scenario = {
                'enteric_fermentation':{'signature':-62.,  'recycle':{2011:(2010,0.97),2012:(2010,0.97)}},
                'manure':              {'signature':-52.,  'recycle':{2011:(2010,0.97),2012:(2010,0.97)}},
                'rice':                {'signature':-63.,  'recycle':{2011:(2010,1.02),2012:(2010,1.02)}},
                'waste_waters':        {'signature':-48.,  'recycle':{2011:(2010,1.03),2012:(2010,1.06)}},
                'landfills':           {'signature':-52.,  'recycle':{2011:(2010,1.01),2012:(2010,1.028)}},
                'biomass_burning':     {'signature':-23.6, 'scaling_gfed':1.4},
                'residential':         {'signature':-30.,  'recycle':{2011:(2010,1.03),2012:(2010,1.28)}},
                'coal':                {'signature':-45.,  'recycle':{2011:(2010,1.035),2012:(2010,1.06)}},
                'oil_production':      {'signature':-40.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'gas':                 {'signature':-40.,  'recycle':{2011:(2010,1.03),2012:(2010,1.05)}},
                'road_transport':      {'signature':-20.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'oil_combustion':      {'signature':-30.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'wetlands':            {'signature':-60., 'orig':'LPJ-Hymn'},
                'wetsoils':            {'signature':-65., 'orig':'LPJ-Hymn'},
                'peats':               {'signature':-70., 'orig':'LPJ-Hymn'},
                'geology':             {'signature':-40.,  'total':40.},
                'termites':            {'signature':-63.}}

    if name == 'optim':
        scenario = {
                'enteric_fermentation':{'signature':-64.,  'recycle':{2011:(2010,0.97),2012:(2010,0.97)}},
                'manure':              {'signature':-54,  'recycle':{2011:(2010,0.97),2012:(2010,0.97)}},
                'rice':                {'signature':-65.,  'recycle':{2011:(2010,1.02),2012:(2010,1.02)}},
                'waste_waters':        {'signature':-50.,  'recycle':{2011:(2010,1.03),2012:(2010,1.06)}},
                'landfills':           {'signature':-54.,  'recycle':{2011:(2010,1.01),2012:(2010,1.028)}},
                'biomass_burning':     {'signature':-23.6, 'scaling_gfed':1.4},
                'residential':         {'signature':-32.,  'recycle':{2011:(2010,1.03),2012:(2010,1.28)}},
                'coal':                {'signature':-47.,  'recycle':{2011:(2010,1.035),2012:(2010,1.06)}},
                'oil_production':      {'signature':-42.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'gas':                 {'signature':-42.,  'recycle':{2011:(2010,1.03),2012:(2010,1.05)}},
                'road_transport':      {'signature':-22.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'oil_combustion':      {'signature':-32.,  'recycle':{2011:(2010,1.01),2012:(2010,1.035)}},
                'wetlands':            {'signature':-60., 'orig':'LPJ-Hymn'},
                'wetsoils':            {'signature':-65., 'orig':'LPJ-Hymn'},
                'peats':               {'signature':-68., 'orig':'LPJ-Hymn'},
                'geology':             {'signature':-42.,  'total':40.},
                'termites':            {'signature':-63.}}
    return scenario
