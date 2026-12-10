# Setup data TEST2_Batch_calibration
# Author: Jan Peter Axelsson
# ------------------------------------------------------------------------------------------------------------------
# 2026-08-28 - Created
# 2026-09-18 - Brought in matplotlib.pylot since used here
# 2026-09-18 - Brought numpy back here since used in several notebooks
# 2026-09-25 - Change indentaiton from 3 spaces to 4 using black
# 2026-10-05 - Modified for OMS
# 2026-10-07 - Diagrams modified for DyMat
# 2026-10-19 - Added clean-up section at the end
# 2026-11-20 - Added describe_general to describe although not complete
# 2026-11-25 - Now component_list_minimum is handled as a parameter the class of FMU_explore
# 2026-12-10 - Change to time_discrete_states
# ------------------------------------------------------------------------------------------------------------------

# ------------------------------------------------------------------------------------------------------------------
#  Framework
# ------------------------------------------------------------------------------------------------------------------

import numpy as np
import scipy.io
import matplotlib.pyplot as plt
import pandas as pd

# ------------------------------------------------------------------------------------------------------------------
#  Specific application constructs:  newplot(), describe()
# ------------------------------------------------------------------------------------------------------------------


# Define standard diagrams
def newplot(title="Batch cultivation", plotType="TimeSeries"):
    """Standard plot window
     title = ''
    two possible diagrams
     diagram = 'TimeSeries' default
     diagram = 'PhasePlane'"""

    # Reset pens
    resetPen()

    # Plot diagram
    if plotType == "TimeSeries":

        ax1 = plt.subplot(2, 1, 1)
        ax2 = plt.subplot(2, 1, 2)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("X and S [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("mu [1/h]")
        ax[1].set_xlabel("Time [h]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
        diagrams.append(
            "ax[0].plot(t, sim_res['data_2'][2],color='r', linestyle=linetype)"
        )
        diagrams.append(
            "ax[0].plot(t, sim_res['data_2'][3],color='b', linestyle=linetype)"
        )
        diagrams.append("ax[0].legend(['X','S'])")
        diagrams.append(
            "ax[1].plot(t, sim_res['data_2'][12],color='r', linestyle=linetype)"
        )

    elif plotType == "Textbook_1":

        ax1 = plt.subplot(2, 1, 1)
        ax2 = plt.subplot(2, 1, 2)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("S [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("X [g/L]")
        ax[1].set_xlabel("Time [h]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
        diagrams.append(
            "ax[0].plot(t, sim_res['data_2'][3],color='b',linestyle=linetype)"
        )
        diagrams.append(
            "ax[1].plot(t, sim_res['data_2'][2],color='b',linestyle=linetype)"
        )

    elif plotType == "Textbook_2":

        ax11 = plt.subplot(2, 2, 1)
        ax12 = plt.subplot(2, 2, 2)
        ax21 = plt.subplot(2, 2, 3)
        ax22 = plt.subplot(2, 2, 4)

        ax11.set_title(title)
        ax11.grid()
        ax11.set_ylabel("S [g/L]")

        ax21.grid()
        ax21.set_ylabel("X [g/L]")
        ax21.set_xlabel("Time [h]")

        ax12.set_title(title)
        ax12.grid()
        ax12.set_ylabel("qS [g/(L*h)]")

        ax22.grid()
        ax22.set_ylabel("mu [1/h]")
        ax22.set_xlabel("Time [h]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
        diagrams.append(
            "ax11.plot(t,sim_res['bioreactor.c[2]'],color='b',linestyle=linetype)"
        )
        diagrams.append(
            "ax21.plot(t,sim_res['bioreactor.c[1]'],color='b',linestyle=linetype)"
        )
        diagrams.append("ax12.set_title('- microscopic world')")
        diagrams.append(
            "ax12.plot(t,-sim_res['bioreactor.culture.q[2]'],color='b',linestyle=linetype)"
        )
        diagrams.append(
            "ax22.plot(t,sim_res['bioreactor.culture.q[1]'],color='b',linestyle=linetype)"
        )

    elif plotType == "Demo_1":

        ax1 = plt.subplot(2, 1, 1)
        ax2 = plt.subplot(2, 1, 2)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("S [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("X [g/L]")
        ax[1].set_xlabel("Time [h]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
        diagrams.append(
#            "ax[0].plot(t, sim_res['data_2'][3], color='b', linestyle=linetype)"
            "ax[0].plot(t, sim_res['Batch.bioreactor.m[2]'] , color='b', linestyle=linetype)"
        )
        diagrams.append(
#            "ax[1].plot(t, sim_res['data_2'][2], color='r', linestyle=linetype)"
            "ax[1].plot(t, sim_res['Batch.bioreactor.m[1]'], color='r', linestyle=linetype)"
        )

    elif plotType == "Demo_2":

        ax1 = plt.subplot(2, 1, 1)
        ax2 = plt.subplot(2, 1, 2)

        ax.clear()
        ax.append(ax1)
        ax.append(ax2)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("S [g/L]")

        ax[1].grid()
        ax[1].set_ylabel("X [g/L]")
        ax[1].set_xlabel("Time [h]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
#        diagrams.append("ax[0].plot(t, sim_res['data_2'][3],'b*')")
        diagrams.append("ax[0].plot(t, sim_res['Batch.bioreactor.m[2]'], 'b*')")
        diagrams.append("ax[1].plot(t, sim_res['Batch.bioreactor.m[1]'], 'r*')")

    elif plotType == "PhasePlane":

        ax1 = plt.subplot(1, 1, 1)

        ax.append(ax1)

        ax[0].set_title(title)
        ax[0].grid()
        ax[0].set_ylabel("S [g/L]")
        ax[0].set_xlabel("X [g/L]")

        # List of commands to be executed by simu() after a simulation
        diagrams.clear()
        diagrams.append(
            "ax[0].plot(sim_res['bioreactor.c[1]'],sim_res['bioreactor.c[2]'],color='b',linestyle=linetype)"
        )

    else:
        print("Plot window type not correct")


# Define describtions partly coded here and partly taken from the FMU
def describe(name, decimals=3):
    """Look up description of culture, media, as well as parameters and variables in the model code"""

    if name == "culture":
        print("Simplified text book model - only substrate S and cell concentration X")

    elif name in ["parts"]:
        describe_parts()

    elif name in ["MSL"]:
        describe_MSL()

    else:
        describe_general(name, decimals)


# ------------------------------------------------------------------------------------------------------------------
#  Startup
# ------------------------------------------------------------------------------------------------------------------

FMU_explore_info()


#------------------------------------------------------------------------------------------------------------------
#  Clean-up
#------------------------------------------------------------------------------------------------------------------

del parValue, parLocation, parCheck
del fmu_model, fmu_process_diagram, component_list_minimum
del MSL_usage, MSL_version, BPL_version
del simulationTime, time_discrete_states
del flag_type, flag_vendor
del lines
