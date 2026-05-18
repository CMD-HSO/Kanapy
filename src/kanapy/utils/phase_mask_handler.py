# -*- coding: utf-8 -*-
"""
Class to handle phase masks for seeding in the Kanapy framework.
It loads a 3D mask from a .npy file, verifies its dimensions against the simulation domain,
and provides methods to check if a given coordinate is within the allowed phase for seeding. 

@author: Rene Zandomeni, CMD-IDEeP, Univeristy of applied Sciences Offenburg
"""
import os
import numpy as np
import scipy.ndimage as ndi
import logging

class PhaseMaskHandler:
    """
    Define a class for handling phase masks in the context of microstructure generation and analysis.

    This class provides functionality to load and manage a 3D phase mask 
    from an external .npy file, which can be used to restrict grain positions
    and voxel assignments during microstructure generation.

    Parameters
    ----------
    mask_source : str or numpy.ndarray
        Path to the .npy file containing the phase mask, or a 3D numpy array in memory.
        The array should contain phase IDs (e.g., 0 for matrix, 1 for particles).
    domain_shape : tuple of int
        The expected shape of the simulation domain (nx, ny, nz) in voxels. The loaded mask will be
        resampled if its shape does not match this domain shape.
    voxel_size : tuple of float
        The physical size of each voxel in the x, y, and z directions (vx, vy, vz).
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
    def __init__(self, mask_source, domain_shape, voxel_size, origin=(0.0, 0.0, 0.0), boundary_softness=0):
        self.mask_source = mask_source
        self.domain_shape = tuple(domain_shape)
        self.voxel_size = voxel_size
        self.origin = origin
        self.boundary_softness = boundary_softness
        self.mask = self.load_and_verify_mask(mask_source, domain_shape)
        self.single_phase_mode = False
        self.phase_masks = {}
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
            logging.warning(f"Phase mask contains values other than 0 and 1: {unique_vals}. Treating non-zeros as 1.")
            mask = (mask > 0).astype(np.int8)
            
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
        
    def is_valid_seed(self, x, y, z, phase=None):
        """Checks if a continuous coordinate falls within the permitted phase."""
        if self.mask is None:
            return True
            
        idx = self.coord_to_voxel_index(x, y, z)
        
        if getattr(self, 'single_phase_mode', False):
            # In single phase mode, phase 0 targets mask_val 1, else targets mask_val 0
            query_phase = 1 if phase == 0 else 0
        else:
            query_phase = phase if phase is not None else 1
            
        if query_phase in self.phase_masks:
            return self.phase_masks[query_phase][idx]
            
        # Fallback if phase integer is unknown
        return False
