"""Science and standard exposure preprocessing."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from shuck.calibration.dark import MasterDark
from shuck.calibration.flat import NormalizedFlat, _fill_invalid_nearest, rotate_to_processing
from shuck.calibration.rectify import DistortionSolution, RectifiedOrder, rectify_order
from shuck.detector import IShellDetectorCalibration, process_raw_frame
from shuck.extraction.background import SlitBounds, edge_samples, fit_slit_bounds
from shuck.io import IShellRawMetadata, read_ishell_raw
from shuck.statistics import robust_weighted_mean


@dataclass(frozen=True)
class SlitPreview:
    """Representative native detector crop and order mapping for extraction QA."""

    order: int
    image: np.ndarray
    extent: tuple[float, float, float, float]
    x: np.ndarray
    y: np.ndarray
    rectified: np.ndarray


@dataclass(frozen=True)
class PreprocessedExposure:
    """One A-beam object exposure after dark, flat, and rectification."""

    orders: tuple[RectifiedOrder, ...]
    metadata: IShellRawMetadata
    source_path: Path
    dark_files: tuple[Path, ...]
    flat_files: tuple[Path, ...]
    plate_scale_arcsec_per_pixel: float | None = None
    slit_bounds: dict[int, SlitBounds] | None = None
    slit_preview: SlitPreview | None = None


def preprocess_exposure(
    path: str | Path,
    detector_calibration: IShellDetectorCalibration,
    master_dark: MasterDark,
    normalized_flat: NormalizedFlat,
    distortion: DistortionSolution,
    *,
    background_method: str = "spextool",
) -> PreprocessedExposure:
    """Dark-subtract, flat-field, and rectify one iSHELL A exposure.

    The behavioral reference is the ``A-Sky/Dark`` path in SpeXTool 5.0.3
    ``xspextool.pro``. As in that path, flat-field variance is not added to
    the object variance.
    """

    if background_method not in {"spextool", "on_slit"}:
        raise ValueError(f"unsupported background method {background_method!r}")
    source = Path(path)
    processed = process_raw_frame(
        read_ishell_raw(source, expected_role="object"), detector_calibration
    )
    if processed.metadata.mode != normalized_flat.mode:
        raise ValueError(
            f"exposure mode {processed.metadata.mode!r} does not match flat mode "
            f"{normalized_flat.mode!r}"
        )
    if processed.metadata.beam != "A":
        raise ValueError("v0.1 preprocessing accepts A-beam object exposures only")
    configuration = (
        processed.metadata.itime,
        processed.metadata.ndr,
        processed.metadata.coadds,
    )
    if (
        master_dark.detector_configuration is not None
        and configuration != master_dark.detector_configuration
    ):
        raise ValueError(
            "science exposure and master dark detector configurations differ: "
            f"{configuration} != {master_dark.detector_configuration}"
        )
    if processed.image.shape != master_dark.image.shape:
        raise ValueError("science exposure and master dark shapes differ")

    with np.errstate(divide="ignore", invalid="ignore"):
        dark_subtracted = processed.image - master_dark.image
        variance = processed.variance + master_dark.variance
    image = rotate_to_processing(dark_subtracted, normalized_flat.rotation)
    variance = rotate_to_processing(variance, normalized_flat.rotation)
    detector_mask = rotate_to_processing(processed.mask, normalized_flat.rotation)
    dark_mask = rotate_to_processing(master_dark.mask, normalized_flat.rotation)
    mask = (
        detector_mask.astype(np.uint16)
        | dark_mask.astype(np.uint16)
        | normalized_flat.mask.astype(np.uint16)
    )
    bounds = None
    preview = None
    if background_method == "on_slit":
        native_mask = (detector_mask != 0) | (dark_mask != 0)
        geometries = distortion.geometries
        samples = np.array([edge_samples(image, native_mask, g) for g in geometries])
        bounds = fit_slit_bounds(samples, geometries)
        g = geometries[len(geometries) // 2]
        if bounds[g.order].evidence == "unsafe_displacement":
            raise ValueError(
                f"{source.name}: illuminated slit displacement exceeds the supported range. "
                "Inspect the detector image and associated flat."
            )
        if bounds[g.order].evidence == "reference_fallback":
            warnings.warn(
                f"{source.name}: slit edges unmeasured; using reference background "
                "regions (BGEVID=reference_fallback)",
                UserWarning,
                stacklevel=2,
            )
        # Small native crop at the central wavelength shows the detector grid
        # and curvature without retaining a complete second detector image.
        mid = g.x_index.shape[1] // 2
        sl = slice(max(0, mid - 96), mid + 96)
        x, y = g.x_index[:, sl], g.y_index[:, sl]
        x0, x1 = max(0, int(x.min()) - 4), min(image.shape[1], int(x.max()) + 5)
        y0, y1 = max(0, int(y.min()) - 12), min(image.shape[0], int(y.max()) + 13)
        preview = SlitPreview(
            g.order,
            image[y0:y1, x0:x1].copy(),
            (x0 - 0.5, x1 - 0.5, y0 - 0.5, y1 - 0.5),
            x.copy(),
            y.copy(),
            np.empty(0),
        )
    with np.errstate(divide="ignore", invalid="ignore"):
        image = image / normalized_flat.image
        variance = variance / normalized_flat.image**2
    invalid = ~np.isfinite(image) | ~np.isfinite(variance) | (variance <= 0)
    mask[invalid] |= np.uint16(1 << 15)

    # Interpolation must see finite values; the propagated mask still rejects
    # every rectified sample whose bilinear footprint touches a repaired pixel.
    interpolation_image = _fill_invalid_nearest(image)
    interpolation_variance = _fill_invalid_nearest(np.where(variance > 0, variance, np.nan))
    rectified = tuple(
        rectify_order(interpolation_image, interpolation_variance, mask, geometry)
        for geometry in distortion.geometries
    )
    if preview is not None:
        preview = replace(preview, rectified=rectified[len(rectified) // 2].image[:, ::8].copy())
    return PreprocessedExposure(
        orders=rectified,
        slit_bounds=bounds,
        slit_preview=preview,
        metadata=processed.metadata,
        source_path=source,
        dark_files=master_dark.input_files,
        flat_files=normalized_flat.input_files,
        plate_scale_arcsec_per_pixel=normalized_flat.plate_scale_arcsec_per_pixel,
    )


def combine_preprocessed_exposures(
    exposures: tuple[PreprocessedExposure, ...],
    *,
    sigma_clip: float = 8.0,
) -> PreprocessedExposure:
    """Build a robust group image for aperture finding and tracing.

    This applies the same robust inverse-variance combination semantics as
    SpeXTool ``mc_meancomb.pro`` independently at every rectified pixel.  The
    result is used only to derive a common extraction model; spectra remain
    extracted and combined as separate exposures.
    """

    if not exposures:
        raise ValueError("at least one preprocessed exposure is required")
    order_numbers = tuple(order.order for order in exposures[0].orders)
    for exposure in exposures[1:]:
        if tuple(order.order for order in exposure.orders) != order_numbers:
            raise ValueError("preprocessed exposures have different order sets")
    combined_orders: list[RectifiedOrder] = []
    for order_index, order_number in enumerate(order_numbers):
        reference = exposures[0].orders[order_index]
        images = np.stack([exposure.orders[order_index].image for exposure in exposures])
        variances = np.stack([exposure.orders[order_index].variance for exposure in exposures])
        masks = np.stack([exposure.orders[order_index].mask for exposure in exposures])
        combined = robust_weighted_mean(
            images,
            variances,
            axis=0,
            sigma=sigma_clip,
            mask=masks == 0,
        )
        output_mask = np.bitwise_or.reduce(
            np.where(combined.good, masks, 0).astype(np.uint16), axis=0
        )
        invalid = ~np.isfinite(combined.mean) | ~np.isfinite(combined.variance)
        output_mask[invalid] |= np.uint16(1 << 15)
        combined_orders.append(
            RectifiedOrder(
                order=order_number,
                wavelength_micron=reference.wavelength_micron.copy(),
                spatial_arcsec=reference.spatial_arcsec.copy(),
                image=combined.mean,
                variance=combined.variance,
                mask=output_mask,
            )
        )
    return PreprocessedExposure(
        orders=tuple(combined_orders),
        metadata=exposures[0].metadata,
        source_path=Path(f"group_stack_{len(exposures)}_exposures"),
        dark_files=tuple(path for exposure in exposures for path in exposure.dark_files),
        flat_files=exposures[0].flat_files,
        plate_scale_arcsec_per_pixel=exposures[0].plate_scale_arcsec_per_pixel,
    )
