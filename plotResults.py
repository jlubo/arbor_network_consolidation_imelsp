#!/bin/python3

# Plot functions for neuronal and synaptic variables as well as spike raster plots

# Copyright 2021-2024 Jannik Luboeinski
# License: Apache-2.0 (http://www.apache.org/licenses/LICENSE-2.0)
# Contact: mail[at]jlubo.net

import numpy as np
import matplotlib.pyplot as plt
import json
import os
import gc
from pathlib import Path
from outputUtilities import getPresynapticId
	
#####################################
# plotResults
# Plots the results of a simulation of synaptic weights changing based on calcium dynamics
# config: configuration parameters in JSON format
# data_stacked: two-dimensional array containing the values of the membrane potential, weights, calcium amount, etc. over time
# timestamp: timestamp of the current trial
# dataset: number of the dataset (usually one neuron/synapse pair) that shall be considered
# mem_dyn_data [optional]: specifies if membrane potential and current shall be plotted
# neuron [optional]: number of the neuron that shall be considered [default: 0]
# pre_neuron [optional]: number of the presynaptic neuron that shall be considered for the synapse [default: 0]
# store_path [optional]: path to store resulting graphics file
# figure_fmt [optional]: format of resulting graphics file
def plotResults(config, data_stacked, timestamp, dataset, mem_dyn_data = False, neuron=0, pre_neuron=0, store_path = ".", figure_fmt = 'png'):

	c_w = config["synapses"]["syn_exc_calcium_plasticity"]["h_0"] # constant determining initial value and dynamics of synaptic weights
	c_late = config["synapses"]["syn_exc_calcium_plasticity"]["c_late"] # constant determining the ratio by which the late-phase weight
	                                                                    # enters the total weight
	#h_scale = 0.8
	cc = json.load(open("color_coding.json", "r"))["color_coding"] # color coding as in Francesco's implementation of the reduced model
	xlim_0 = -1 # lower limit of time axis, in min
	xlim_1 = config["simulation"]["runtime"] / 60 + 1# upper limit of time axis, in min
	xlim_auto = False # auto-adjustment of x-axis

	data_stacked = np.concatenate(([data_stacked[0,:]], data_stacked), axis=0) # add "fake" datapoints for highlighting initial values
	time = data_stacked[:,0] / 60 / 1000 # time values, in min
	time[0] -= 1 # added datapoints for initial values at -1 min
	
	# data simulated with Francesco's code for comparison
	comp_data_stacked = np.loadtxt('comp_data_ltp_det.txt')	
	comp_time = comp_data_stacked[:,0]

	# adapt depending on whether membrane dynamics shall be plotted or not
	if mem_dyn_data:
		num_rows = 3 # number of rows in figure array
		data_ptr = 3+dataset*12 # pointer to the first column of synapse data
	else:
		num_rows = 2 # number of rows in figure array
		data_ptr = 1+dataset*10

	# normalize early- and late-phase weight
	V_PSD_0 = data_stacked[0,data_ptr+3]
	if V_PSD_0 == 0:
		V_PSD_0 = np.nan
	h = data_stacked[:,data_ptr] # early-phase weight
	#z = data_stacked[:,data_ptr+3]/V_PSD_0*c_w # late-phase weight, equals normalized and scaled V_PSD
	z = c_w + (data_stacked[:,data_ptr+3]/V_PSD_0 - 1)*c_w*c_late # late-phase weight, equals normalized and scaled V_PSD (changes are scaled by `c_late`)
	#theta_nucl_ltp = config["synapses"]["syn_exc_calcium_plasticity"]["theta_nucl"]*h_scale/c_w # normalized and scaled LTP nucleation threshold
	#theta_nucl_ltd = -config["synapses"]["syn_exc_calcium_plasticity"]["theta_nucl"]*h_scale/c_w # normalized and scaled LTD nucleation threshold
	w = h + z # total synaptic weight

	fig, axes = plt.subplots(nrows=num_rows, ncols=1, sharex=False, figsize=(10, 10), height_ratios=[1.5, 1.0, 1.0]) # create figure with 'num_rows' subfigures

	# set axis labels and y range for synaptic weight and calcium dynamics
	axes[0].set_xlabel("Time (min)")
	axes[0].set_ylabel("Synaptic weight (%)")
	axes[0].set_xlim(xmin=xlim_0, xmax=xlim_1, auto=xlim_auto)
	ax0twin = axes[0].twinx() # create twin axis
	ax0twin.set_ylabel("Calcium/CaN/CaMKII amount")
	axes[0].set_ylim(-5, 280)
	ax0twin.set_ylim(-0.5, 20.5)
	
	# plot synaptic weight dynamics, normalized by their respective initial value
	axes[0].plot(time, (h/c_w + 1)*100, color="#800000", label='Early-phase', marker='None', zorder=9) # shifted for better visualization/interpretability
	axes[0].plot(time, (z/c_w)*100, color="#1f77b4", label='Late-phase', marker='None', zorder=8) # based on V_PSD
	axes[0].plot(time, (w/c_w)*100, color="#ff7f0e", label='Total', marker='None', zorder=7)
	#axes[0].axhline(y=(theta_nucl_ltp + 1)*100, label='Nucl. thresh.s', linestyle='dotted', color="#777777", zorder=4)
	#axes[0].axhline(y=(theta_nucl_ltd + 1)*100, linestyle='dotted', color="#777777", zorder=4)

	# plot data of calcium dynamics (hack employing two axes because zorder of twin axis is not recognized otherwise)
	axes[0].plot(time, data_stacked[:,data_ptr+5]*10, color="#c8c896", label='Ca', linestyle='solid', marker='None', zorder=6) # multiplied by 10 to comply with this axis
	axes[0].axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_p"]*10, label='LTP thresh.', linestyle='dashdot', color="#969664", zorder=5) # multiplied by 10 to comply with this axis
	axes[0].axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_d"]*10, label='LTD thresh.', linestyle='dashed', color="#969696", zorder=5) # multiplied by 10 to comply with this axis
	axes[0].plot(time, data_stacked[:,data_ptr+8]*10, color="#dddddd", label='CaN', linestyle='dotted', marker='None', zorder=8) # multiplied by 10 to comply with this axis
	axes[0].plot(time, data_stacked[:,data_ptr+9]*10, color="#111111", label='CaMKII', linestyle='dashed', marker='None', zorder=7) # multiplied by 10 to comply with this axis

	# create legend for synaptic weight and calcium dynamics
	handles, labels = axes[0].get_legend_handles_labels()
	handles_twin, labels_twin = ax0twin.get_legend_handles_labels()
	legend = axes[0].legend(handles + handles_twin, labels + labels_twin, loc="lower right", ncols=2, framealpha=0.8)
	legend.set_zorder(10)

	'''
	if mem_dyn_data:
		# set axis labels for membrane potential and current plots
		axes[1].set_xlabel("Time (min)")
		axes[1].set_ylabel("Membrane potential (mV)")
		axes[1].set_xlim(xmin=xlim_0, xmax=xlim_1, auto=xlim_auto)
		axes[1].set_ylim(-71, -54)
		#axes[1].set_ylim(-80, 80)
		ax1twin = axes[1].twinx() # create twin axis for axes[1]
		ax1twin.set_ylabel("Current (nA)")
		ax1twin.set_ylim(-2, 4)
		
		# plot data for membrane potential and current data
		ax1g1 = axes[1].plot(time, data_stacked[:,data_ptr-2], color="#ff0000", label='Membrane pot.', marker='None', zorder=10)
		ax1g2 = ax1twin.plot(time, data_stacked[:,data_ptr-1], color="#ffee00", label='Membrane curr.', marker='None', zorder=9)
		
		# create common legend for axes[1] and ax1twin
		handles, labels = axes[1].get_legend_handles_labels()
		handles_twin, labels_twin = ax1twin.get_legend_handles_labels()
		axes[1].legend(handles + handles_twin, labels + labels_twin, loc="center right", framealpha=0.8)
	'''

	# set axis labels for spine volume and calcium dynamics
	axes[1].set_xlabel("Time (min)")
	axes[1].set_ylabel("Volume (µm³)")
	axes[1].set_xlim(xlim_0, xlim_1, auto=xlim_auto)
	#ax1twin = axes[1].twinx() # create twin axis
	#ax1twin.set_ylabel("Calcium amount")
	
	# plot data of spine volume dynamics
	axes[1].plot(time, data_stacked[:,data_ptr+1]+data_stacked[:,data_ptr+2], color=cc['V_tot'], label='V_tot', marker='None', zorder=6)
	axes[1].plot(time, data_stacked[:,data_ptr+4], linestyle='dashed', color=cc['V_eff'], label='V_eff', marker='None', zorder=7)
	axes[1].plot(time, data_stacked[:,data_ptr+3], color=cc['Vpsd'], label='V_PSD', marker='None', zorder=8)
	axes[1].plot(time, data_stacked[:,data_ptr+1], color=cc['Vs'], label='V_s', marker='None', zorder=7)
	axes[1].plot(time, data_stacked[:,data_ptr+2], linestyle='dashed', color=cc['Vd'], label='V_d', marker='None', zorder=8)

	# plot comparison data of plasticity dynamics
	#axes[1].plot(comp_time, comp_data_stacked[:,1]+comp_data_stacked[:,2], linestyle='dotted', color="#111111", marker='None', zorder=7) # V_tot
	#axes[1].plot(comp_time, comp_data_stacked[:,4], linestyle='dotted', color="#111111", marker='None', zorder=8) # V_eff
	#axes[1].plot(comp_time, comp_data_stacked[:,3], linestyle='dotted', color="#111111", marker='None', zorder=9) # V_PSD 
	#axes[1].plot(comp_time, comp_data_stacked[:,1], linestyle='dotted', color="#111111", marker='None', zorder=8) # V_s
	#axes[1].plot(comp_time, comp_data_stacked[:,2], linestyle='dotted', color="#111111", marker='None', zorder=9) # V_d

	# plot data of calcium dynamics
	#ax1twin.plot(time, data_stacked[:,data_ptr+5], color="#c8c896", label='Ca', linestyle='dashed', marker='None', zorder=6)
	#ax1twin.axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_p"], label='LTP thresh.', linestyle='dotted', color="#969664", zorder=5)
	#ax1twin.axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_d"], label='LTD thresh.', linestyle='dashdot', color="#969696", zorder=5)
		
	# create legend for spine volume dynamics dynamics
	legend = axes[1].legend(loc="center right", ncols=2, framealpha=0.8)
	#handles, labels = axes[1].get_legend_handles_labels()
	#handles_twin, labels_twin = ax1twin.get_legend_handles_labels()
	#legend = axes[1].legend(handles + handles_twin, labels + labels_twin, loc="center right", ncols=2, framealpha=0.8)
	legend.set_zorder(10)

	#----------------------------------------------------------------------------------
	# set axis labels for plasticity-related product (PRP) and signal triggering PRP synthesis (SPS)plots
	axes[num_rows-1].set_xlabel("Time (min)")
	axes[num_rows-1].set_ylabel("PRP concentration (µM)")
	axes[num_rows-1].set_xlim(xmin=xlim_0, xmax=xlim_1, auto=xlim_auto)
	#axes[num_rows-1].set_ylim(-0.1, 15.1)
	axLtwin = axes[num_rows-1].twinx() # create twin axis for axes[num_rows-1]
	axLtwin.set_ylabel("SPS amount (1e-21 mol)")
	
	# plot data for PRP and SPS dynamics
	axes[num_rows-1].plot(time, data_stacked[:,data_ptr+6], color='#008000', label='PRP', marker='None', zorder=8)
	axLtwin.plot(time, data_stacked[:,data_ptr+7], color="red", label='SPS', marker='None', linestyle="-.", zorder=9)
	#axLtwin.plot(time, data_stacked[:,data_ptr+5], color="#c8c896", label='Ca', marker='None', zorder=8)
	axLtwin.axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_pro"], label='PRP synthesis thresh.', linestyle='dotted', color="#607000", zorder=5)
	#axLtwin.axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_p"], label='LTP thresh.', linestyle='dashed', color="#969664", zorder=8)
	#axLtwin.axhline(y=config["synapses"]["syn_exc_calcium_plasticity"]["theta_d"], label='LTD thresh.', linestyle='dashed', color="#969696", zorder=7)
	
	# create legend for PRP and SPS plots
	handles, labels = axes[num_rows-1].get_legend_handles_labels()
	handles_twin, labels_twin = axLtwin.get_legend_handles_labels()
	legend = axLtwin.legend(handles + handles_twin, labels + labels_twin, loc="center right", framealpha=0.8)
	#axes[num_rows-1].legend(loc="center left")
	legend.set_zorder(10)

	# save figure in given format (e.g., 'png' or 'svg')
	fig.savefig(os.path.join(store_path, f"{timestamp}_traces_neuron_{neuron}_synapse_{pre_neuron}to{neuron}.{figure_fmt}"))
	plt.close()

#####################################
# plotRaster
# Plots a spike raster, highlighting different neuronal subpopulations by different colors
# config: configuration parameters in JSON format
# spikes_stacked: two-dimensional array containing the neuron and time of each spike
# timestamp: timestamp of the current trial
# store_path [optional]: path to store resulting graphics file
# figure_fmt [optional]: format of resulting graphics file
def plotRaster(config, spikes_stacked, timestamp, store_path = ".", figure_fmt = 'png'):
	N_CA = int(config["populations"]["N_CA"])
	N_exc = int(config["populations"]["N_exc"]) 
	N_inh = int(config["populations"]["N_inh"])
	N = N_exc + N_inh # total number of neurons

	xlim_0 = 0 # lower limit of x-axis
	xlim_1 = config["simulation"]["runtime"]*1000 # upper limit of x-axis
	
	#plt.axhspan(0, N_CA, color='k', alpha=0.5) # background color
	#plt.axhspan(N_exc, N, color='r', alpha=0.5) # background color
	
	mask_CA = (spikes_stacked[1] < N_CA)
	mask_exc = np.logical_and(spikes_stacked[1] >= N_CA, spikes_stacked[1] < N_exc)
	mask_inh = (spikes_stacked[1] >= N_exc)
	
	marker_type = '.' # ',' 
	marker_size = 1
	plt.plot(spikes_stacked[0][mask_CA], spikes_stacked[1][mask_CA], marker_type, color='blue', markersize=marker_size)
	plt.plot(spikes_stacked[0][mask_exc], spikes_stacked[1][mask_exc], marker_type, color='blue', markersize=marker_size)
	plt.plot(spikes_stacked[0][mask_inh], spikes_stacked[1][mask_inh], marker_type, color='red', markersize=marker_size)
	
	plt.xlim(xlim_0, xlim_1)
	plt.ylim(0, N)
	plt.xlabel('Time (ms)', fontsize=12)
	plt.ylabel('Neuron index', fontsize=12)
	yticklabels=np.linspace(0, N, num=5, endpoint=False)
	plt.yticks(yticklabels, yticklabels, rotation='horizontal')
	plt.gca().set_yticklabels(['{:.0f}'.format(y) for y in yticklabels])	
	plt.tight_layout()
	plt.savefig(os.path.join(store_path, timestamp + '_spike_raster.' + figure_fmt), dpi=800)
	plt.close()

#####################################
if __name__ == '__main__':
	rawpaths = Path(".")
	timestamp = None

	for path in sorted(rawpaths.iterdir()):

		tpath = os.path.split(str(path))[1] # take tail

		if not path.is_dir() and "_traces.txt" in tpath:
			timestamp = tpath.split("_traces")[0]
			
			config = json.load(open(timestamp + "_config.json", "r"))
			
			data_stacked = np.loadtxt(timestamp + '_traces.txt')
			spikes_stacked = np.loadtxt(timestamp + '_spikes.txt').transpose()
			
			#plotResults(config, data_stacked, timestamp, 0, mem_dyn_data = True, figure_fmt = 'svg')

			sample_gid_list = config['simulation']['sample_gid_list'] # list of the neurons that are to be probed (given by number/gid)
			sample_pre_list = config['simulation']['sample_pre_list'] # list of the presynaptic neurons for probing synapses (one value for each value in `sample_gid`; -1: no synapse probing)
	
			for i in range(len(sample_gid_list)):
				sample_gid = sample_gid_list[i]
				sample_presyn_gid = getPresynapticId(sample_pre_list, i)
				plotResults(config, data_stacked, timestamp, i, mem_dyn_data = True, neuron=sample_gid, pre_neuron=sample_presyn_gid, figure_fmt = 'svg')
	
			if spikes_stacked.size != 0:
				plotRaster(config, spikes_stacked, timestamp, figure_fmt = 'png')
			else:
				print("No spike data to plot...")
