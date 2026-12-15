import { makeConfig } from 'lib/helpers';
import { cartoTileUrl } from './carto';

export const BACKGROUNDS = makeConfig([
  {
    id: 'light',
    label: 'Map',
    source: {
      id: 'light',
      type: 'raster',
      tiles: [
        cartoTileUrl('https://tiles.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}.png'),
        cartoTileUrl('https://a.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}.png'),
        cartoTileUrl('https://b.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}.png'),
        cartoTileUrl('https://c.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}.png'),
        cartoTileUrl('https://d.basemaps.cartocdn.com/light_nolabels/{z}/{x}/{y}.png'),
      ],
      tileSize: 256,
    },
    layer: {
      id: 'bg-light',
      source: 'light',
      type: 'raster',
    },
  },
  {
    id: 'satellite',
    label: 'Satellite',
    source: {
      id: 'satellite',
      type: 'raster',
      tiles: [
        'https://tiles.maps.eox.at/wmts/1.0.0/s2cloudless-2020_3857/default/GoogleMapsCompatible/{z}/{y}/{x}.png',
      ],
      tileSize: 256,
    },
    layer: {
      id: 'bg-satellite',
      source: 'satellite',
      type: 'raster',
    },
  },
]);

export type BackgroundName = keyof typeof BACKGROUNDS;
