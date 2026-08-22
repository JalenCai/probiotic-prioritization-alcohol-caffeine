# Figure quality assurance

Target manuscript width: **7.2 inches**. Minimum newly drawn text: **8 pt**.
TIFF exports are losslessly compressed (LZW, with Deflate fallback if the LZW
writer fails validation).

| Deliverable | Source | Status |
|---|---|---|
| Figure 1D | 2700 px pathway export, content-corrected mapping | Full-width; whitespace trimmed; raster source retained |
| Figure 1E | 2700 px pathway export, content-corrected mapping | Full-width; whitespace trimmed; raster source retained |
| Figure 1A–C | Direct panel exports | Issued separately at full width to prevent multi-panel text shrinkage |
| Figure 2A–C | 3840 × 2160 composite | Cropped and issued separately at full width |
| Figure 3A–B | Published overlap counts | Redrawn with 9–12 pt vector text |
| Figure 3C | 9 × 16 abundance matrix | Rebuilt as vector heatmap with 8–12 pt text |

The two enrichment filenames supplied by Drive are reversed relative to their
biological content. The build script maps the sphingolipid/histidine/pyrimidine
panel to **Figure 1D (downregulated)** and the carbapenem/clavulanic-acid/
sulfoquinovose panel to **Figure 1E (upregulated)**.

The source pathway plots contain baked-in labels. A fully vector Figure 1D/E
still requires the pathway enrichment result table; changing DPI metadata or
AI-upscaling would not recover those data.

The individual Figure 1 and Figure 2 panels are the publication deliverables.
The older one-page composites are retained only for reference because shrinking
them to 7.2 inches would violate the 8-point target.
