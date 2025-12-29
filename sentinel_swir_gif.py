import geemap
import ee
import json
import os
import math
from datetime import datetime, timedelta
from PIL import Image, ImageDraw, ImageFont, ImageSequence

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

# 2. Define Time Range (Last 1 month)
end_date = datetime.now()
start_date = end_date - timedelta(days=90)

print(f"Searching for imagery from {start_date.strftime('%Y-%m-%d')} to {end_date.strftime('%Y-%m-%d')}...")

# 3. Filter Sentinel-2 Collection
collection = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(roi)
    .filterDate(start_date, end_date)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30)))

count = collection.size().getInfo()
print(f"Found {count} raw tiles matching criteria.")

if count > 0:
    # Pre-calculate total AOI pixels for coverage check (scale=500m for speed)
    check_scale = 500
    total_pixels = ee.Image.constant(1).clip(roi).reduceRegion(
        reducer=ee.Reducer.count(),
        geometry=roi,
        scale=check_scale,
        maxPixels=1e9
    ).getNumber('constant')

    # 4. Mosaic images by date
    # This prevents flickering if the AOI spans multiple tiles.
    def mosaic_by_date(col):
        dates = col.aggregate_array('system:time_start')
        # Convert timestamps to date strings to find unique days
        unique_dates = dates.map(lambda t: ee.Date(t).format('YYYY-MM-dd')).distinct()
        
        def create_mosaic(date_str):
            d = ee.Date(date_str)
            daily_col = col.filterDate(d, d.advance(1, 'day'))
            img = daily_col.mosaic().clip(roi)
            
            # Calculate coverage
            # Use the first band to check for valid data
            valid_pixels = img.select(0).reduceRegion(
                reducer=ee.Reducer.count(),
                geometry=roi,
                scale=check_scale,
                maxPixels=1e9
            ).getNumber(img.bandNames().get(0))
            
            coverage = ee.Number(valid_pixels).divide(total_pixels)
            
            return img.set({
                'system:time_start': d.millis(),
                'coverage': coverage
            })
            
        return ee.ImageCollection(unique_dates.map(create_mosaic))

    print("Processing daily mosaics and checking coverage...")
    daily_collection = mosaic_by_date(collection).filter(ee.Filter.gte('coverage', 0.8)).sort('system:time_start')
    
    final_count = daily_collection.size().getInfo()
    print(f"Images after coverage filtering (>80%): {final_count}")
    
    if final_count > 0:
        # Fetch dates for annotation
        dates_list = daily_collection.aggregate_array('system:time_start').map(lambda t: ee.Date(t).format('YYYY-MM-dd')).getInfo()

        # 5. Prepare Visualization with Boundaries
        # Load Administrative Boundaries (Level 2 for Districts)
        admins = ee.FeatureCollection("FAO/GAUL/2015/level2").filterBounds(roi)
        
        def visualize_with_boundaries(img):
            # Base SWIR visualization (RGB)
            base = img.visualize(min=0, max=4000, bands=['B12', 'B8', 'B4'])
            
            # Create boundary overlay
            # Paint features with value 1, width 3 for visibility
            boundaries = ee.Image().byte().paint(admins, 1, 3)
            # Visualize boundaries as Yellow (FFFF00)
            boundaries_vis = boundaries.visualize(palette=['FFFF00'], min=0, max=1)
            
            # Blend boundaries on top of base
            return base.blend(boundaries_vis).set('system:time_start', img.get('system:time_start'))

        print("Applying visualization and administrative boundaries...")
        rgb_collection = daily_collection.map(visualize_with_boundaries)

        # 6. Generate GIF
        out_gif = os.path.join(work_dir, "sentinel2_swir_timelapse.gif")
        if os.path.exists(out_gif):
            os.remove(out_gif)

        print(f"Generating GIF to {out_gif} ...")
        
        # Since collection is already RGB, we don't pass bands/min/max
        video_args = {
            'dimensions': 4000,
            'region': roi,
            'framesPerSecond': 0.2,
            'crs': 'EPSG:3857'
        }
        
        url = rgb_collection.getVideoThumbURL(video_args)
        geemap.download_file(url, out_gif)
        print("GIF generation complete.")

        # 7. Add Place Names (Annotation)
        print("Fetching place names and annotating GIF...")
        
        # Get centroids of districts for labeling
        # We create a clean list of dicts: [{'name': '...', 'lon': ..., 'lat': ...}, ...]
        places = admins.map(lambda f: f.set({'name': f.get('ADM2_NAME'), 'centroid': f.geometry().centroid()}))
        places_list = places.reduceColumns(ee.Reducer.toList(2), ['name', 'centroid']).get('list').getInfo()
        
        labels = []
        for p in places_list:
            name = p[0]
            coords = p[1]['coordinates'] # GeoJSON coordinates [lon, lat]
            if name and coords:
                labels.append({'name': name, 'lon': coords[0], 'lat': coords[1]})

        # Calculate Transform (Lat/Lon -> Web Mercator -> Pixels)
        # 1. Get ROI bounds in Lat/Lon
        roi_coords = roi.bounds().getInfo()['coordinates'][0]
        lons = [c[0] for c in roi_coords]
        lats = [c[1] for c in roi_coords]
        
        def to_mercator(lon, lat):
            r_major = 6378137.000
            x = r_major * math.radians(lon)
            if lat > 89.5: lat = 89.5
            if lat < -89.5: lat = -89.5
            y = r_major * math.log(math.tan(math.pi / 4.0 + lat * (math.pi / 180.0) / 2.0))
            return x, y

        min_x, min_y = to_mercator(min(lons), min(lats))
        max_x, max_y = to_mercator(max(lons), max(lats))
        
        # Calculate scale based on the exported dimension (4000px)
        width_m = max_x - min_x
        height_m = max_y - min_y
        scale = 4000 / max(width_m, height_m)

        # Annotate Frames
        with Image.open(out_gif) as im:
            frames = []
            try:
                font = ImageFont.truetype("arial.ttf", 60)
            except IOError:
                font = ImageFont.load_default()

            for i, frame in enumerate(ImageSequence.Iterator(im)):
                frame = frame.convert("RGB")
                draw = ImageDraw.Draw(frame)
                
                # Add Date Title
                if i < len(dates_list):
                    draw.text((frame.width / 2, 100), dates_list[i], font=font, fill="black", stroke_width=2, stroke_fill="white", anchor="mm")
                
                for label in labels:
                    lx, ly = to_mercator(label['lon'], label['lat'])
                    px = (lx - min_x) * scale
                    py = (max_y - ly) * scale # Y is inverted in pixels
                    
                    # Draw text with outline for visibility
                    draw.text((px, py), label['name'], font=font, fill="black", stroke_width=2, stroke_fill="white", anchor="mm")
                frames.append(frame)
            
            # Save annotated GIF
            frames[0].save(out_gif, save_all=True, append_images=frames[1:], loop=0, duration=im.info.get('duration', 200))
            
        print("Annotation complete.")
    else:
        print("No images found with >80% coverage.")
else:
    print("No images found matching the criteria.")
