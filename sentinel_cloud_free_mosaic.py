import geemap
import ee
import json
import os
import webbrowser
from datetime import datetime, timedelta

# Initialize Earth Engine
try:
    ee.Initialize(project='peaceful-elf-482610-g3')
except Exception:
    ee.Authenticate()
    ee.Initialize(project='peaceful-elf-482610-g3')

# Define working directory and paths
work_dir = os.getcwd()
geojson_file = os.path.join(work_dir, 'maasaigpt_aoi_v1.geojson')

# 1. Load Area of Interest
if not os.path.exists(geojson_file):
    print(f"Error: GeoJSON file not found at {geojson_file}")
    exit()

with open(geojson_file) as f:
    roi = ee.Geometry(json.load(f))

# 2. Define Time Range (Last 90 days, matching the GIF script)
end_date = datetime.now()
start_date = end_date - timedelta(days=90)

print(f"Searching for imagery from {start_date.strftime('%Y-%m-%d')} to {end_date.strftime('%Y-%m-%d')}...")

# 3. Filter Sentinel-2 Collection
collection = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(roi)
    .filterDate(start_date, end_date)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30)))

count = collection.size().getInfo()
print(f"Found {count} tiles. Processing cloud removal...")

if count > 0:
    # 4. Cloud Masking Function
    # Uses the SCL (Scene Classification Layer) band
    def mask_s2_clouds(image):
        scl = image.select('SCL')
        # SCL Classes to mask:
        # 3: Cloud Shadows, 8: Cloud Medium, 9: Cloud High, 10: Cirrus, 11: Snow
        mask = scl.neq(3).And(scl.neq(8)).And(scl.neq(9)).And(scl.neq(10)).And(scl.neq(11))
        return image.updateMask(mask)

    # Apply mask to collection
    masked_collection = collection.map(mask_s2_clouds)

    # 5. Create Mosaic
    # "More recent image becomes the reference or baseline image."
    # We sort by time ascending. mosaic() composites the collection such that 
    # the last image (most recent) is on top.
    sorted_collection = masked_collection.sort('system:time_start', True)
    
    final_mosaic = sorted_collection.mosaic().clip(roi)

    # 6. Visualization (SWIR False Color)
    vis_params = {
        'min': 0,
        'max': 4000,
        'bands': ['B12', 'B8', 'B4']
    }

    # Generate HTML Map for verification
    Map = geemap.Map()
    Map.centerObject(roi)
    
    # Create a "Raw" mosaic for comparison (No cloud masking)
    # This shows what the mosaic would look like if we just took the most recent pixels
    raw_mosaic = collection.sort('system:time_start', True).mosaic().clip(roi)

    # Create Split Panel View
    # Left: Raw (Cloudy), Right: Processed (Cloud Free)
    left_layer = geemap.ee_tile_layer(raw_mosaic, vis_params, 'Raw Mosaic (Most Recent)')
    right_layer = geemap.ee_tile_layer(final_mosaic, vis_params, 'Cloud Free Mosaic')
    
    Map.split_map(left_layer, right_layer)
    
    # Add Administrative Boundaries
    admins = ee.FeatureCollection("FAO/GAUL/2015/level2").filterBounds(roi)
    style = {'color': 'FFFF00', 'width': 1, 'fillColor': '00000000'}
    Map.addLayer(admins.style(**style), {}, "Districts")

    html_file = os.path.join(work_dir, "sentinel2_cloud_free_verification.html")
    Map.to_html(html_file)
    print(f"Verification map saved to: {html_file}")
    webbrowser.open(html_file)

    # 7. Download GeoTIFFs
    
    # Download Raw Mosaic (for comparison)
    raw_tif = os.path.join(work_dir, "sentinel2_raw_mosaic.tif")
    print(f"Downloading raw mosaic to {raw_tif} (scale=20m)...")
    geemap.download_ee_image(
        raw_mosaic,
        filename=raw_tif,
        scale=20,
        region=roi,
        crs='EPSG:3857'
    )

    # Download Cloud Removed Mosaic
    tif_file = os.path.join(work_dir, "sentinel2_cloud_removed_mosaic.tif")
    print(f"Downloading cloud-removed mosaic to {tif_file} (scale=20m)...")
    
    # Using 20m resolution as B12 (SWIR) is native 20m.
    geemap.download_ee_image(
        final_mosaic,
        filename=tif_file,
        scale=20, 
        region=roi,
        crs='EPSG:3857'
    )
    print("Downloads complete.")

else:
    print("No images found.")
