##### importing libriaries for analysis and visualisation
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import rasterio 
from rasterio.enums import Resampling ##### Importing a resampling pkg as Geotiff is too large to display by itself
import pandas as pd
import geopandas as gpd
import xlrd

######### OPENING AND READING LIBRARIES (GVP ETC) ###########################

##### Opening the NOAA 30 Arc Second ETOPO Landmask
print("Uploading NOAA 30 Arc Second Landmask")

with rasterio.open("/mnt/c/Users/wgws0511/Documents/Scripts/EBOI_MAPS/Data/ETOPO_2022_v1_30s_N90W180_bed.tif") as src:
    elev = src.read(
        1, 
        out_shape=(
            src.height // 20,
            src.width // 20
        ), 
        resampling = Resampling.average
    )
    bounds = src.bounds

print("Successfully imported Landmask")

print("...")

print("Uploading Smithsonian GVP Holocene Volcano Database")

##### Reading the GVP Holocene Volcano list and appending colums from the databse into separate variables  
GVP = pd.read_csv(
    "/mnt/c/Users/wgws0511/Documents/Scripts/EBOI_MAPS/Data/GVP_Volcano_List_Holocene_202611050902.csv",
    header = 1
    )
print("Successfully Imported GVP Volcano Database")
print("...")
print(GVP)

Volc_name = GVP["Volcano Name"]  ##### Defining the Name of a Volcano from GVP database
Volc_lat = GVP["Latitude"] ##### Defining Volcano lattitude from GVP database
Volc_long = GVP["Longitude"] ##### Defining Volcano longitude from database
Volc_LKE = GVP["Last Known Eruption"] ##### Defining the Last Known eruption of volcanoes from GVP database. 

print(Volc_LKE)


#### importing 'bursts' dataset cotining all the burst components for SAR images globally

print("Uploading burst dataset")
print("...")
bursts = gpd.read_file(
    "/mnt/c/Users/wgws0511/Documents/Scripts/EBOI_MAPS/Data/burst-id-geometries-simple-0.18.0.geojson"
)
print("Successfully Imported burst dataset")
print(len(bursts))
print(list(bursts.columns))





##### REWRITING GVP DATABASE TO GET RID OF BCE AND CE FROM LKE COLUMNS ########################################################

original = GVP["Last Known Eruption"].copy()

GVP["Last Known Eruption"] = (
    original
    .str.extract(r"(\d+)")[0]
    .astype(float)
)

GVP.loc[original.str.contains("BCE", na=False),
        "Last Known Eruption"] *= -1

GVP.loc[original == "Unknown",
        "Last Known Eruption"] = np.nan

print("Contents of LKE Column now:", GVP["Last Known Eruption"])



######### CREATING FILE CONTAINING A CUTOFF NUMBER OF VOLCS FOR A PERIOD IN TIME (I.E. 2010)

Oldest_Volc_Erup = 2010

GVP_2010s = GVP[GVP["Last Known Eruption"]>= Oldest_Volc_Erup]

print(GVP_2010s["Last Known Eruption"])

GVP.to_csv("/mnt/c/Users/wgws0511/Documents/Scripts/EBOI_MAPS/Data/GVP_modified.csv", index=False)





#################################################################### DEBUGGING INFORMATION

##### SOME DEBUGGING / INFO 

bursts = gpd.read_file(
    "/mnt/c/Users/wgws0511/Documents/Scripts/EBOI_MAPS/Data/burst-id-geometries-simple-0.18.0.geojson"
    )

print("\nColumns:")
print(bursts.columns)

print("\nOrbit passes:")
print(bursts["orbit_pass"].unique())

print("\nOrbit counts:")
print(bursts["orbit_pass"].value_counts())

print("\nLand flag:")
print(bursts["is_land"].value_counts())

print("\nUnique burst IDs:")
print(bursts["burst_id_jpl"].nunique())

print("\nTotal bursts:")
print(len(bursts))

print(
    bursts["orbit_pass"].value_counts()
)

print(
    bursts["orbit_pass"].unique()
)

ascending = bursts[
    bursts["orbit_pass"] == "ASCENDING"
]

descending = bursts[
    bursts["orbit_pass"] == "DESCENDING"
]

print("No. of Ascending Bursts:", len(ascending))
print("No. of Descending Bursts:", len(descending))

land_bursts = bursts[
    bursts["is_land"] == 1
]

ascending_land = land_bursts[
    land_bursts["orbit_pass"] == "ASCENDING"     ###### calculating for ascending paths 
]

descending_land = land_bursts[
    land_bursts["orbit_pass"] == "DESCENDING"   ###### now for descending paths
]

print("No. of Ascending Land Bursts:", len(ascending_land))
print("No. of Descending Land Bursts:", len(descending_land))





#########################################################################################################

# FUNCTION FOR extending the land bursts 

##########################################################################################################


def extend_polygon_axes(poly, long_ext=10000, short_ext=4000):

    if poly.is_empty:
        return poly

    # Handle MultiPolygons
    if poly.geom_type == "MultiPolygon":
        return MultiPolygon([
            extend_polygon_axes(part, long_ext, short_ext)
            for part in poly.geoms
        ])

    coords = np.asarray(poly.exterior.coords)[:-1, :2]

    if len(coords) != 4:
        return poly

    p1, p2, p3, p4 = coords

    # Adjacent edge vectors
    v1 = p2 - p1
    v2 = p4 - p1

    L1 = np.linalg.norm(v1)
    L2 = np.linalg.norm(v2)

    # Determine which edge is long and short
    if L1 >= L2:
        long_vec = v1 / L1
        short_vec = v2 / L2
    else:
        long_vec = v2 / L2
        short_vec = v1 / L1

    # Extend corners
    new_p1 = p1 - long_ext*long_vec - short_ext*short_vec
    new_p2 = p2 + long_ext*long_vec - short_ext*short_vec
    new_p3 = p3 + long_ext*long_vec + short_ext*short_vec
    new_p4 = p4 - long_ext*long_vec + short_ext*short_vec

    return Polygon([
        new_p1,
        new_p2,
        new_p3,
        new_p4
    ])

#################### RUNNING A TEST TO CHECK WORKS ON A SINGLE PARALLELOGRAM #######################################

test = extend_polygon_axes(
    asc_m.geometry.iloc[3],
    long_ext=10000,
    short_ext=4000
)

fig, ax = plt.subplots()

gpd.GeoSeries([asc_m.geometry.iloc[3]]).plot(
    ax=ax,
    facecolor="none",
    edgecolor="blue"
)

gpd.GeoSeries([test]).plot(
    ax=ax,
    facecolor="none",
    edgecolor="red"
)

plt.show()



