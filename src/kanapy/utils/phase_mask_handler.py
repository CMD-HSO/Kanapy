# -*- coding: utf-8 -*-
"""
Class to handle phase masks for particle seeding in the Kanapy framework.
It loads a 3D mask from a .npy file, verifies its dimensions against the simulation domain,
and provides methods to check if a given coordinate is within the allowed phase for seeding. 

@author: Rene Zandomeni, CMD-IDEeP, Univeristy of Applied Sciences Offenburg
"""
import os
import numpy as np
import scipy.ndimage as ndi
import logging
import hashlib

class PhaseMaskHandler:
    """

    This class provides functionality to load and manage a 3D phase mask 
    from an external .npy file, which can be used to restrict grain positions
    and voxel assignments during microstructure generation.

    Parameters
    ----------
    mask_source : str or numpy.ndarray
        Path to the .npy file containing the phase mask, or a 3D numpy array in memory.
        The array should contain phase IDs (e.g., 0 for phase 1, 1 for phase 2).
    domain_shape : tuple of int
        The expected shape of the simulation domain (nx, ny, nz) in voxels. The loaded mask will be
        resampled if its shape does not match this domain shape.
    voxel_size : tuple of float
        The physical size of each voxel in the x, y, and z directions (vx, vy, vz).
    grain_descriptor : dict or None, optional
        A descriptor for the statistical grain properties obtained from EBSD.
    origin : tuple of float, optional
        The physical coordinates of the origin of the simulation domain (ox, oy, oz).
        Default is (0.0, 0.0, 0.0).
    boundary_softness : int, optional
        The number of voxels by which to expand the allowed seeding region around the boundaries of the mask.
        This can help to avoid issues with seeding too close to the edges of the allowed regions
        Default is 0 (no expansion).
    
        
    Attributes
    ----------
    mask : np.ndarray
        The loaded and possibly resampled phase mask as a 3D numpy array.
    phase_masks : dict
        A dictionary mapping phase integers to boolean masks indicating allowed seeding regions for each phase.
    mask_source : str or numpy.ndarray
        The source of the phase mask (file path or in-memory array).
    domain_shape : tuple of int
        The shape of the simulation domain in voxels.
    voxel_size : tuple of float
        The physical size of each voxel in the x, y, and z directions.
    grain_descriptor : dict or None
        Descriptor for the statistical grain properties obtained from EBSD.
    origin : tuple of float
        The physical coordinates of the origin of the simulation domain.
    boundary_softness : int
        The number of voxels by which to expand the allowed seeding region around the boundaries of the mask.
    single_phase_mode : bool
        A flag indicating whether the mask is being used in single phase mode (True) or multi
        phase mode (False). In single phase mode, the mask is interpreted as defining one phase (e.g., particles)
        with the complementary phase (e.g., matrix) automatically defined as the inverse of the mask.
    

    Notes
    -----
    - The class assumes that the phase mask is binary (0 and 1) where 0 typically represents the matrix phase and 1 represents the particle phase.
    - If the loaded mask contains values other than 0 and 1, they will be treated as 1 (allowed phase).     
      A matrix phase is automatically added with a complementary fraction (1 - vf)
    - The `is_valid_seed` method checks if a given coordinate falls within the allowed phase for seeding, taking into account the specified phase and any boundary softness.
    - The class can be extended to support more than two phases by using different integer values in the mask and managing them in the `phase_masks` dictionary.
    """
    def __init__(self, mask_source, domain_shape, voxel_size, grain_descriptor=None, origin=(0.0, 0.0, 0.0), boundary_softness=0):
        '''Initializes the PhaseMaskHandler with the provided parameters and loads the phase mask.'''

        self.mask_source = mask_source
        self.domain_shape = tuple(domain_shape)
        self.voxel_size = voxel_size
        self.grain_descriptor = grain_descriptor
        self.origin = origin
        self.boundary_softness = boundary_softness
        self.mask = self.load_and_verify_mask(mask_source, domain_shape)
        self.single_phase_mode = False
        self.phase_masks = {}
        self._nearest_allowed_indices = {}
        self._nearest_allowed_distances = {}
        self._signed_distance_fields = {}
        self._signed_distance_gradients = {}
        if self.mask is not None:
            self._prepare_phase_masks()
            
    def _prepare_phase_masks(self):
        """Pre-computes allowed regions for each phase, applying morphological dilation if requested."""
        # We ensure phases 0 and 1 are always computed
        unique_phases = set(np.unique(self.mask)).union({0, 1})
        for p in unique_phases:
            base_mask = (self.mask == p)
            if self.boundary_softness > 0:
                # Expands the allowed zone by `boundary_softness` voxels in all 3D directions
                self.phase_masks[p] = ndi.binary_dilation(base_mask, iterations=self.boundary_softness)
            else:
                self.phase_masks[p] = base_mask

    def _resolve_phase(self, phase):
        if getattr(self, 'single_phase_mode', False):
            return 1 if phase == 0 else 0
        return phase if phase is not None else 1

    def _get_nearest_allowed_indices(self, phase):
        if phase in self._nearest_allowed_indices:
            return self._nearest_allowed_indices[phase]
        mask = self.phase_masks.get(phase)
        if mask is None:
            return None
        distances, indices = ndi.distance_transform_edt(~mask, return_indices=True)
        self._nearest_allowed_indices[phase] = indices
        self._nearest_allowed_distances[phase] = distances
        return indices

    def _get_signed_distance_field(self, phase):
        if phase in self._signed_distance_fields:
            return self._signed_distance_fields[phase]
        mask = self.phase_masks.get(phase)
        if mask is None:
            return None
        dist_in = ndi.distance_transform_edt(mask, sampling=self.voxel_size)
        dist_out = ndi.distance_transform_edt(~mask, sampling=self.voxel_size)
        signed = dist_in - dist_out
        self._signed_distance_fields[phase] = signed
        return signed

    def _get_signed_distance_gradient(self, phase):
        if phase in self._signed_distance_gradients:
            return self._signed_distance_gradients[phase]
        sdf = self._get_signed_distance_field(phase)
        if sdf is None:
            return None
        grads = np.gradient(sdf, *self.voxel_size, edge_order=1)
        self._signed_distance_gradients[phase] = grads
        return grads

    def _seed_to_int(self, seed):
        if seed is None:
            return 0
        if isinstance(seed, (int, np.integer)):
            return int(seed)
        digest = hashlib.sha256(str(seed).encode('utf-8')).hexdigest()
        return int(digest[:8], 16)

    def _deterministic_subvoxel_offset(self, seed, scale=0.4):
        seed_int = self._seed_to_int(seed)
        rng = np.random.RandomState(seed_int & 0xFFFFFFFF)
        offsets = (rng.rand(3) * 2.0 - 1.0) * float(scale)
        return offsets * np.array(self.voxel_size, dtype=float)
        
    def load_and_verify_mask(self, mask_source, domain_shape):
        """Loads the mask array and verifies its dimensions against the domain setup."""
        if mask_source is None:
            return None

        if isinstance(mask_source, np.ndarray):
            mask = mask_source
        elif isinstance(mask_source, (str, os.PathLike)):
            try:
                mask = np.load(os.fspath(mask_source))
            except Exception as e:
                raise FileNotFoundError(f"Failed to load phase mask from {mask_source}: {e}")
        else:
            raise TypeError('mask_source must be a .npy filepath or a numpy array.')
            
        if mask.shape != self.domain_shape:
            logging.info(f"Phase mask shape {mask.shape} differs from domain shape {self.domain_shape}. Resampling mask...")
            # Berechne die Zoom-Faktoren für alle 3 Achsen
            zoom_factors = [n / float(o) for n, o in zip(self.domain_shape, mask.shape)]
            # order=1 bedeutet trilineare Interpolation (Vorteil: glättet die Kanten einer groben Maske)
            mask_resampled = ndi.zoom(mask, zoom_factors, order=1)
            # Maske wieder auf binär (0 und 1) schwellenwerten
            mask = (mask_resampled >= 0.5).astype(np.int8)
            
        unique_vals = np.unique(mask)
        if not np.all(np.isin(unique_vals, [0, 1])):
            logging.warning(f"Phase mask contains values other than 0 and 1: {unique_vals}. Renumbering phases starting at 0")
            # Renumber phases to start at 0 e.g. given mask contains alues 3 and 6 correct to 0 = 3 and 1 = 6
            unique_vals = np.sort(unique_vals)
            for i, val in enumerate(unique_vals):
                mask[mask == val] = i
        return mask

    def coord_to_voxel_index(self, x, y, z):
        """Converts continuous coordinates to discrete voxel indices based on the mask grid."""
        if self.mask is None:
            return None
            
        i = int(np.floor((x - self.origin[0]) / self.voxel_size[0]))
        j = int(np.floor((y - self.origin[1]) / self.voxel_size[1]))
        k = int(np.floor((z - self.origin[2]) / self.voxel_size[2]))
        
        # Clamp indices to valid ranges to avoid Out-of-Bounds if slightly outside
        i = max(0, min(i, self.domain_shape[0] - 1))
        j = max(0, min(j, self.domain_shape[1] - 1))
        k = max(0, min(k, self.domain_shape[2] - 1))
        
        return (i, j, k)

    def coord_to_voxel_index_strict(self, x, y, z):
        """Converts coordinates to voxel indices and reports if they are in bounds."""
        i = int(np.floor((x - self.origin[0]) / self.voxel_size[0]))
        j = int(np.floor((y - self.origin[1]) / self.voxel_size[1]))
        k = int(np.floor((z - self.origin[2]) / self.voxel_size[2]))
        in_bounds = (0 <= i < self.domain_shape[0] and
                     0 <= j < self.domain_shape[1] and
                     0 <= k < self.domain_shape[2])
        return (i, j, k), in_bounds

    def voxel_index_to_coord_center(self, idx):
        """Converts a voxel index to the physical coordinate of its center."""
        i, j, k = idx
        x = self.origin[0] + (i + 0.5) * self.voxel_size[0]
        y = self.origin[1] + (j + 0.5) * self.voxel_size[1]
        z = self.origin[2] + (k + 0.5) * self.voxel_size[2]
        return (x, y, z)
        
    def is_valid_seed(self, x, y, z, phase=None):
        """Checks if a continuous coordinate falls within the permitted phase."""
        if self.mask is None:
            return True
            
        idx = self.coord_to_voxel_index(x, y, z)

        query_phase = self._resolve_phase(phase)
        if query_phase in self.phase_masks:
            return self.phase_masks[query_phase][idx]
            
        # Fallback if phase integer is unknown
        return False

    def are_points_inside(self, points, phase=None):
        """Checks if all points fall within the permitted phase and domain bounds."""
        if self.mask is None:
            return True

        query_phase = self._resolve_phase(phase)
        mask = self.phase_masks.get(query_phase)
        if mask is None:
            return False

        pts = np.asarray(points, dtype=float)
        if pts.size == 0:
            return True

        idx = np.floor((pts - np.array(self.origin)) / np.array(self.voxel_size)).astype(int)
        in_bounds = (
            (idx[:, 0] >= 0) & (idx[:, 0] < self.domain_shape[0]) &
            (idx[:, 1] >= 0) & (idx[:, 1] < self.domain_shape[1]) &
            (idx[:, 2] >= 0) & (idx[:, 2] < self.domain_shape[2])
        )
        if not np.all(in_bounds):
            return False

        return bool(mask[idx[:, 0], idx[:, 1], idx[:, 2]].all())

    def signed_distance_at(self, x, y, z, phase=None, strict=True):
        """Returns signed distance to the phase boundary at a coordinate."""
        if self.mask is None:
            return None

        query_phase = self._resolve_phase(phase)
        sdf = self._get_signed_distance_field(query_phase)
        if sdf is None:
            return None

        idx, in_bounds = self.coord_to_voxel_index_strict(x, y, z)
        if not in_bounds:
            if strict:
                return -np.inf
            idx = self.coord_to_voxel_index(x, y, z)

        return float(sdf[idx])

    def ray_march_distance(self, x, y, z, direction, phase=None,
                           max_distance=None, step_size=None, max_steps=256):
        """Ray-march along a direction until leaving the permitted phase."""
        if self.mask is None:
            return max_distance if max_distance is not None else 0.0

        query_phase = self._resolve_phase(phase)
        if query_phase not in self.phase_masks:
            return 0.0

        direction = np.asarray(direction, dtype=float)
        norm = np.linalg.norm(direction)
        if norm == 0.0:
            return 0.0
        direction /= norm

        if step_size is None:
            step_size = float(np.min(self.voxel_size))
        if max_distance is None:
            max_distance = float(np.max(self.domain_shape) * np.max(self.voxel_size))
        if max_distance <= 0.0:
            return 0.0

        max_steps = int(max_steps) if max_steps is not None else int(np.ceil(max_distance / step_size))
        dist = 0.0
        steps = 0
        while dist < max_distance and steps < max_steps:
            sx = x + direction[0] * dist
            sy = y + direction[1] * dist
            sz = z + direction[2] * dist
            if self.signed_distance_at(sx, sy, sz, phase=query_phase, strict=True) <= 0.0:
                return max(dist - step_size, 0.0)
            dist += step_size
            steps += 1

        return max_distance

    def project_to_valid_point(self, x, y, z, phase=None, seed=None, max_iters=8, step_size=None):
        """Projects a coordinate inside the mask using SDF gradient push."""
        if self.mask is None:
            return (x, y, z), True

        query_phase = self._resolve_phase(phase)
        if query_phase not in self.phase_masks:
            return (x, y, z), False

        idx = self.coord_to_voxel_index(x, y, z)
        if self.phase_masks[query_phase][idx]:
            return (x, y, z), True

        sdf = self._get_signed_distance_field(query_phase)
        grads = self._get_signed_distance_gradient(query_phase)
        if sdf is None or grads is None:
            return self._project_to_center_with_offset(x, y, z, query_phase, seed)

        if step_size is None:
            step_size = 0.5 * float(np.min(self.voxel_size))
        if step_size <= 0.0:
            step_size = 1.0

        pos = np.array([x, y, z], dtype=float)
        for _ in range(int(max_iters)):
            idx, in_bounds = self.coord_to_voxel_index_strict(pos[0], pos[1], pos[2])
            if not in_bounds:
                break
            sdf_val = float(sdf[idx])
            if sdf_val > 0.0:
                return (pos[0], pos[1], pos[2]), False
            grad = np.array([grads[0][idx], grads[1][idx], grads[2][idx]], dtype=float)
            if not np.all(np.isfinite(grad)):
                break
            norm = np.linalg.norm(grad)
            if norm < 1e-12:
                break
            direction = grad / norm
            step = max(step_size, -sdf_val + step_size)
            pos = pos + direction * step

        return self._project_to_center_with_offset(x, y, z, query_phase, seed)

    def project_to_valid_center(self, x, y, z, phase=None):
        """Projects a coordinate to the nearest allowed voxel center if outside the mask."""
        if self.mask is None:
            return (x, y, z), True

        query_phase = self._resolve_phase(phase)
        if query_phase not in self.phase_masks:
            return (x, y, z), False

        idx = self.coord_to_voxel_index(x, y, z)
        if self.phase_masks[query_phase][idx]:
            return (x, y, z), True

        indices = self._get_nearest_allowed_indices(query_phase)
        if indices is None:
            return (x, y, z), False

        i = int(indices[0][idx])
        j = int(indices[1][idx])
        k = int(indices[2][idx])
        return self.voxel_index_to_coord_center((i, j, k)), False

    def _project_to_center_with_offset(self, x, y, z, phase, seed):
        center, inside = self.project_to_valid_center(x, y, z, phase=phase)
        offset = self._deterministic_subvoxel_offset(seed)
        px = center[0] + offset[0]
        py = center[1] + offset[1]
        pz = center[2] + offset[2]
        return (px, py, pz), inside

    def get_safe_voxel_coords(self, phase, min_distance):
        """
        Returns a list of voxel coordinates that are at least `min_distance` away from the phase boundary.
        The coordinates are returned in physical units (x, y, z) rather than voxel indices.
        """
        query_phase = self._resolve_phase(phase)
        if query_phase not in self.phase_masks:
            return []

        # Get the signed distance field for the specified phase
        sdf_array = self._get_signed_distance_field(query_phase)

        # Find all voxel indices where the signed distance is greater than or equal to the minimum distance
        valid_indices = np.argwhere(sdf_array >= min_distance)
        if len(valid_indices) == 0:
            return []    
        # Convert voxel indices to physical coordinates (x, y, z) in the center of each voxe
        coords = np.array([ self.voxel_index_to_coord_center(tuple(idx)) for idx in valid_indices ])

        # Add the origin offset to the coordinates if the origin is defined
        if hasattr(self, 'origin') and self.origin is not None:
            coords += self.origin
            
        return coords
