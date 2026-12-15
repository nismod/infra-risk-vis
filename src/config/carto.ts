const apiKey = process.env.REACT_APP_CARTO_API_KEY;

export function cartoTileUrl(url: string): string {
  if (!apiKey) return url;

  const separator = url.includes('?') ? '&' : '?';
  return `${url}${separator}api_key=${encodeURIComponent(apiKey)}`;
}
