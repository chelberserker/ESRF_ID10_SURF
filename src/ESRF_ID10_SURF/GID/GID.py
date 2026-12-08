import h5py
import time
import os
import copy
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import lmfit
from lmfit.models import GaussianModel, LorentzianModel, VoigtModel, PseudoVoigtModel, LinearModel, ConstantModel

from ..utils import decode_h5_string, safe_join, sanitize_filename_component

MAX_MYTHEN_GAP = 1000

# --- Main GID Class ---

class GID:
    """
    Main class for processing GID (Grazing Incidence Diffraction) data.

    This class handles loading data from HDF5 files, processing it (normalization,
    conversion to reciprocal space), and visualizing/saving the results.

    Attributes:
        file (str): Path to the HDF5 data file.
        scans (np.ndarray): Array of scan numbers to be processed.
        alpha_i_name (str): Name of the incident angle motor/counter.
        detector_name (str): Name of the detector dataset.
        monitor_name (str): Name of the monitor counter.
        transmission_name (str): Name of the transmission counter.
        att_name (str): Name of the attenuator counter.
        cnttime_name (str): Name of the counting time counter.
        angle_name (str): Name of the angle motor (e.g., 'delta').
        energy_name (str): Name of the energy motor.
        PX0 (float): Pixel index of the direct beam (or reference pixel).
        mythen_gap (int): Gap size in pixels between detector modules.
        PPD (float): Pixels per degree calibration factor.
        I0 (float): Incident intensity normalization factor.
        saving_dir (str): Directory where output files will be saved.
        data (np.ndarray): Raw detector data.
        angle (np.ndarray): Array of angles corresponding to the data.
        alpha_i (np.ndarray): Incident angle values.
        monitor (np.ndarray): Monitor counts.
        transmission (np.ndarray): Transmission values.
        attenuator (np.ndarray): Attenuator values.
        cnttime (np.ndarray): Counting times.
        energy (float): Beam energy in keV.
        sample_name (str): Name of the sample extracted from metadata.
        Pi (int or str): Surface pressure (Pi) value if available.
        data_gap (np.ndarray): Processed 2D data map with gap handling.
        qz (np.ndarray): Array of qz values.
        qxy (np.ndarray): Array of qxy values.
    """

    def __init__(self, file, scans, alpha_i_name='chi', detector_name='mythen2', monitor_name='mon',
                 transmission_name='autof_eh1_transm', att_name='autof_eh1_curratt', cnttime_name='sec',
                 PX0=50, mythen_gap=120, PPD=198.5, pixel_size_qxz=0.055, angle_name='delta', energy_name='monoe',
                 I0=1e12, saving_dir= None, *args, **kwargs):
        """
        Initialize the GID processor.

        Args:
            file (str): Path to the HDF5 file.
            scans (list or int): List of scan numbers or a single scan number.
            alpha_i_name (str, optional): Name of incident angle dataset. Defaults to 'chi'.
            detector_name (str, optional): Name of detector dataset. Defaults to 'mythen2'.
            monitor_name (str, optional): Name of monitor dataset. Defaults to 'mon'.
            transmission_name (str, optional): Name of transmission dataset. Defaults to 'autof_eh1_transm'.
            att_name (str, optional): Name of attenuator dataset. Defaults to 'autof_eh1_curratt'.
            cnttime_name (str, optional): Name of count time dataset. Defaults to 'sec'.
            PX0 (float, optional): Direct beam pixel position. Defaults to 50.
            mythen_gap (int, optional): Number of pixels in the detector gap. Defaults to 120.
            PPD (float, optional): Pixels per degree. Defaults to 198.5.
            pixel_size_qxz (float, optional): Pixel size in reciprocal space (unused in init). Defaults to 0.055.
            angle_name (str, optional): Name of the angle motor. Defaults to 'delta'.
            energy_name (str, optional): Name of the energy motor. Defaults to 'monoe'.
            I0 (float, optional): Normalization intensity. Defaults to 1e12.
            saving_dir (str, optional): Directory to save outputs. Defaults to None (creates based on sample name).
            *args: Variable length argument list.
            **kwargs: Arbitrary keyword arguments.
        """
        self.file = file
        self.scans = np.atleast_1d(np.asarray(scans))
        if self.scans.size == 0:
            raise ValueError("scans must contain at least one scan number.")
        if not (0 <= int(mythen_gap) <= MAX_MYTHEN_GAP):
            raise ValueError(
                f"mythen_gap must be between 0 and {MAX_MYTHEN_GAP}, got {mythen_gap}."
            )
        if PPD == 0:
            raise ValueError("PPD must be non-zero.")
        if I0 <= 0:
            raise ValueError(f"I0 must be positive, got {I0}.")

        self.alpha_i_name = alpha_i_name
        self.detector_name = detector_name
        self.monitor_name = monitor_name
        self.transmission_name = transmission_name
        self.att_name = att_name
        self.energy_name = energy_name
        self.cnttime_name = cnttime_name
        self.angle_name = angle_name

        self.PX0 = PX0
        self.mythen_gap = int(mythen_gap)
        self.PPD = PPD
        self.I0 = I0

        # Initialize attributes to store data
        self.data = np.empty((0, 0))  # Placeholder for the data
        self.angle = np.array([])
        self.alpha_i = np.array([])
        self.monitor = np.array([])
        self.transmission = np.array([])
        self.attenuator = np.array([])
        self.cnttime = np.array([])
        self.energy = 0.0
        self.sample_name = ""
        self.Pi = 100
        self.saving_dir = saving_dir



        # Processed data containers
        self.data_gap = None
        self.data_gap_e = None
        self.qz = None
        self.qxy = None

        self.__load_data__()
        self.__process_2D_data__()
        self._check_saving_dir()

    @staticmethod
    def _get_required_dataset(h5_file, path):
        ds = h5_file.get(path)
        if ds is None:
            raise KeyError(f"Required HDF5 dataset not found: '{path}'")
        return ds

    def __load_single_scan__(self, ScanN, h5_file=None):
        """
        Load data for a single scan from the HDF5 file.

        Args:
            ScanN (str): The scan number as a string.
            h5_file (h5py.File, optional): Open HDF5 file handle to reuse.

        Raises:
            Exception: If there is an error reading the file or dataset.
        """
        print('Loading scan #{}'.format(ScanN))

        def _read(f):
            self.data = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.detector_name}")[()]
            self.angle = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.angle_name}")[()]
            self.alpha_i = self._get_required_dataset(f, f"{ScanN}.1/instrument/positioners/{self.alpha_i_name}")[()]
            self.monitor = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.monitor_name}")[()]
            self.transmission = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.transmission_name}")[()]
            self.attenuator = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.att_name}")[()]
            self.cnttime = self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.cnttime_name}")[()]

            energy = self._get_required_dataset(f, f"{ScanN}.1/instrument/positioners/{self.energy_name}")[()]
            self.energy = float(np.mean(energy))

            sample_name_ds = f.get(f"{ScanN}.1/sample/name")
            if sample_name_ds is not None:
                self.sample_name = decode_h5_string(sample_name_ds[()])

            pi_ds = f.get(f"{ScanN}.1/measurement/fb_Pi")
            if pi_ds is not None:
                Pi = np.mean(pi_ds[()])
                if Pi < 90:
                    self.Pi = int(np.round(Pi, 0))
                else:
                    self.Pi = ''

        try:
            if h5_file is not None:
                _read(h5_file)
            else:
                with h5py.File(self.file, "r") as f:
                    _read(f)
        except Exception as e:
            print(f"Error loading scan {ScanN}: {e}")
            raise

        print('Loaded scan #{}'.format(ScanN))

    def __load_data__(self, skip_points=1):
        """
        Load data from all specified scans.

        If multiple scans are provided, they are concatenated.

        Args:
            skip_points (int, optional): Number of initial points to skip in each scan
                (often used to skip the start of a scan where motors are accelerating). Defaults to 1.
        """
        t0 = time.time()
        print("Start loading data.")

        with h5py.File(self.file, "r") as f:
            first_ScanN = str(self.scans[0])
            self.__load_single_scan__(first_ScanN, h5_file=f)

            if len(self.scans) > 1:
                data_chunks = [self.data]
                angle_chunks = [self.angle]
                monitor_chunks = [self.monitor]
                transm_chunks = [self.transmission]
                att_chunks = [self.attenuator]
                cnttime_chunks = [self.cnttime]

                for each in self.scans[1:]:
                    ScanN = str(each)
                    print(f'Loading scan {ScanN}')

                    try:
                        data_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.detector_name}")[skip_points:]
                        )
                        angle_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.angle_name}")[skip_points:]
                        )
                        monitor_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.monitor_name}")[skip_points:]
                        )
                        transm_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.transmission_name}")[skip_points:]
                        )
                        att_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.att_name}")[skip_points:]
                        )
                        cnttime_chunks.append(
                            self._get_required_dataset(f, f"{ScanN}.1/measurement/{self.cnttime_name}")[skip_points:]
                        )
                        print(f'Loaded scan #{ScanN}')
                    except Exception as e:
                        print(f"Error appending scan {ScanN}: {e}")

                self.data = np.concatenate(data_chunks, axis=0)
                self.angle = np.concatenate(angle_chunks, axis=0)
                self.monitor = np.concatenate(monitor_chunks, axis=0)
                self.transmission = np.concatenate(transm_chunks, axis=0)
                self.attenuator = np.concatenate(att_chunks, axis=0)
                self.cnttime = np.concatenate(cnttime_chunks, axis=0)

        print("Loading completed. Reading time %3.3f sec" % (time.time() - t0))

    def get_qz(self, pixels):
        """
        Calculate the vertical scattering vector qz.

        Args:
            pixels (np.ndarray): Array of pixel indices (vertical position on detector).

        Returns:
            np.ndarray: Array of qz values in inverse Angstroms.
        """
        # Calculate qz. Assuming alpha_i is scalar or matches dimensions if it varies.
        # Here we treat alpha_i as a scalar (first value) if it's an array to produce a 1D qz array for pixels.
        alpha_i = self.alpha_i[0] if np.size(self.alpha_i) > 1 else self.alpha_i

        wavelength = 12.398 / self.energy   # in Angstroms
        k0 = 2 * np.pi / wavelength

        # pixels are an array
        qz = k0 * (np.sin(np.deg2rad(alpha_i)) + np.sin(np.deg2rad((pixels - self.PX0) / self.PPD)))
        return qz

    def get_qxy(self, angle):
        """
        Calculate the horizontal scattering vector qxy.

        Args:
            angle (float or np.ndarray): In-plane scattering angle in degrees.

        Returns:
            float or np.ndarray: qxy value(s) in inverse Angstroms.
        """
        wavelength = 12.398 / self.energy
        k0 = 2 * np.pi / wavelength
        qxy = 2 * k0 * np.sin(np.deg2rad(angle / 2))
        return qxy

    def __process_2D_data__(self):
        """
        Process the raw 2D detector data.

        This involves:
        1. Handling the physical gap in the detector modules.
        2. Normalizing data by monitor and transmission.
        3. Calculating qz and qxy axes.
        """
        t0 = time.time()
        print("Start processing 2D data.")
        nx, ny = np.shape(self.data)

        # Handle gaps in detector modules (Mythen is built from 2 modules)
        # Specific slicing for Mythen detector (1280 pixels per module)
        if ny >= 2559:
            map2Dm = np.ones((nx, ny + self.mythen_gap))
            map2Dm[:, 0:1279] = self.data[:, 0:1279]
            map2Dm[:, (1280 + self.mythen_gap):(2559 + self.mythen_gap)] = self.data[:, 1280:2559]
        else:
            # Fallback if dimensions don't match expectation
            print(f"Warning: Data shape {self.data.shape} does not match expected Mythen format. Using raw data.")
            map2Dm = self.data

        nxm, nym = np.shape(map2Dm)

        # Normalize by monitor and transmission
        norm_factor = self.transmission * self.monitor / self.monitor[0]
        # Avoid division by zero
        norm_factor = np.where(norm_factor == 0, 1.0, norm_factor)
        inv_norm = 1.0 / (norm_factor[:, np.newaxis] * self.I0)

        self.data_gap = map2Dm * inv_norm
        self.data_gap_e = np.sqrt(np.maximum(map2Dm, 0.0)) * inv_norm

        self.qz = self.get_qz(np.arange(nym))
        self.qxy = self.get_qxy(self.angle)

        print("Processing completed. Processing time %3.3f sec \n\n" % (time.time() - t0))

    def plot_2D_image(self, ax=None, save=False, **kwargs):
        """
        Plot the 2D GID map in reciprocal space (qxy vs qz).

        Args:
            ax (matplotlib.axes.Axes, optional): Axes to plot on. If None, a new figure is created.
            save (bool, optional): Whether to save the figure to disk. Defaults to False.
            **kwargs: Additional arguments passed to `imshow`.

        Returns:
            matplotlib.axes.Axes: The axes containing the plot.
        """
        if ax is None:
            fig, ax0 = plt.subplots(nrows=1, ncols=1, figsize=(6, 6), layout='tight')
        else:
            ax0 = ax

        # Determine colormap limits for better contrast
        mean_val = np.mean(self.data_gap)
        std_val = np.std(self.data_gap)
        _vmin = np.log10(max(mean_val - std_val, 1e-12))  # Avoid log of negative/zero
        _vmax = np.log10(mean_val + 3 * std_val)

        # extent=[xmin, xmax, ymin, ymax]
        # data_gap is (angles, pixels). Rot90 rotates it.
        # qxy corresponds to angles (rows originally), qz corresponds to pixels (cols originally).
        # np.rot90(m, k=1) rotates 90 degrees counter-clockwise.
        # Original: rows=angles(x), cols=pixels(z).
        # Rotated: rows=pixels(z), cols=angles(x) (reversed).


        im = ax0.imshow(np.log10(np.rot90(self.data_gap)), aspect='equal', vmin=_vmin, vmax=_vmax,
                        extent=(np.min(self.qxy), np.max(self.qxy), np.min(self.qz), np.max(self.qz)), **kwargs)

        ax0.set_xlabel('$q_{xy}, \\AA^{-1}$')
        ax0.set_ylabel('$q_{z}, \\AA^{-1}$')

        if save:
            print('Saving 2D GID map.')
            self._save_figure(ax0.get_figure(), '2Dmap')

        return ax0

    def get_qxy_cut(self, qz_min, qz_max):
        """
        Extract a 1D cut along qxy by integrating over a range of qz.

        Args:
            qz_min (float): Minimum qz value.
            qz_max (float): Maximum qz value.

        Returns:
            list: A list containing [qxy, intensity_profile].
                  intensity_profile is sum of counts in the qz range.
        """
        # Find indices for qz range
        qz_indices = np.where((self.qz > qz_min) & (self.qz < qz_max))[0]
        if len(qz_indices) == 0:
            print(f"Warning: No data in qz range [{qz_min}, {qz_max}]")
            return [self.qxy, np.zeros_like(self.qxy)]

        cut_qxy = np.sum(self.data_gap[:, qz_indices], axis=1)
        return [self.qxy, cut_qxy]

    def save_qxy_cut(self, qz_min, qz_max, **kwargs):
        """
        Save the qxy cut data to a text file.

        Args:
            qz_min (float): Minimum qz value.
            qz_max (float): Maximum qz value.
            **kwargs: Additional keyword arguments.
        """
        qxy, cut_qxy = self.get_qxy_cut(qz_min, qz_max)
        out = np.array([qxy, cut_qxy])

        self._ensure_sample_dir()

        safe_sample = sanitize_filename_component(self.sample_name, default="sample")
        fname = 'GID_{}_scan_{}_qxy_cut_{}_{}_A.dat'.format(
            safe_sample, self.scans, qz_min, qz_max)
        filename = safe_join(self.saving_dir, fname)

        np.savetxt(filename, out.T)
        print('GID cut saved as: {}'.format(filename))

    def _plot_cut(self, x, y, xlabel, ylabel, label, ax=None, save=False, filename=None, **kwargs):
        """
        Generic plotting function for 1D cuts.
        """
        if ax is None:
            fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(6, 6), layout='tight')
        else:
            fig = ax.get_figure()

        ax.plot(x, y, 'o', markersize=5, label=label, **kwargs)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.legend()

        if save:
            if filename is None:
                raise ValueError("Filename must be provided if save is True.")
            self._ensure_sample_dir()
            print(f'Saving plot to {filename}')
            fig.savefig(filename)

    def plot_qxy_cut(self, qz_min, qz_max, ax=None, save=False, **kwargs):
        """
        Plot the qxy cut.

        Args:
            qz_min (float): Minimum qz value.
            qz_max (float): Maximum qz value.
            ax (matplotlib.axes.Axes, optional): Axes to plot on.
            save (bool, optional): Whether to save the figure. Defaults to False.
            **kwargs: Additional arguments.
        """
        qxy, cut_qxy = self.get_qxy_cut(qz_min, qz_max)
        label = f'$Cut\\: {qz_min:.2f}<q_z<{qz_max:.2f}$'
        filename = safe_join(self.saving_dir, f'qxy_cut_{qz_min}_{qz_max}_A.png') if save else None
        self._plot_cut(qxy, cut_qxy, '$q_{xy}, \\AA^{-1}$', 'Intensity', label, ax, save, filename, **kwargs)

    def get_qz_cut(self, qxy_min, qxy_max):
        """
        Extract a 1D cut along qz by integrating over a range of qxy.

        Args:
            qxy_min (float): Minimum qxy value.
            qxy_max (float): Maximum qxy value.

        Returns:
            list: A list containing [qz, intensity_profile].
        """
        qxy_indices = np.where((self.qxy > qxy_min) & (self.qxy < qxy_max))[0]
        if len(qxy_indices) == 0:
            print(f"Warning: No data in qxy range [{qxy_min}, {qxy_max}]")
            return [self.qz, np.zeros_like(self.qz)]

        cut_qz = np.sum(self.data_gap[qxy_indices, :], axis=0)
        return [self.qz, cut_qz]

    def save_qz_cut(self, qxy_min, qxy_max, **kwargs):
        """
        Save the qz cut data to a text file.

        Args:
            qxy_min (float): Minimum qxy value.
            qxy_max (float): Maximum qxy value.
            **kwargs: Additional keyword arguments.
        """
        qz, cut_qz = self.get_qz_cut(qxy_min, qxy_max)
        out = np.array([qz, cut_qz])

        self._ensure_sample_dir()

        safe_sample = sanitize_filename_component(self.sample_name, default="sample")
        fname = 'GID_{}_scan_{}_qz_cut_{}_{}_A.dat'.format(
            safe_sample, self.scans, qxy_min, qxy_max)
        filename = safe_join(self.saving_dir, fname)

        np.savetxt(filename, out.T)
        print('GID cut saved as: {}'.format(filename))

    def plot_qz_cut(self, qxy_min, qxy_max, ax=None, save=False, **kwargs):
        """
        Plot the qz cut.

        Args:
            qxy_min (float): Minimum qxy value.
            qxy_max (float): Maximum qxy value.
            ax (matplotlib.axes.Axes, optional): Axes to plot on.
            save (bool, optional): Whether to save the figure. Defaults to False.
            **kwargs: Additional arguments.
        """
        qz, cut_qz = self.get_qz_cut(qxy_min, qxy_max)
        label = f'$Cut\\: {qxy_min:.2f}<q_{{xy}}<{qxy_max:.2f}$'
        filename = safe_join(self.saving_dir, f'qz_cut_{qxy_min}_{qxy_max}_A.png') if save else None
        self._plot_cut(qz, cut_qz, '$q_{z}, \\AA^{-1}$', 'Intensity', label, ax, save, filename, **kwargs)

    def plot_quick_analysis(self, save=False, fig=None):
        """
        Perform a quick standard analysis plot including the 2D map and representative qxy cuts.

        Args:
            save (bool, optional): Whether to save the figure. Defaults to False.
        """
        if fig is None:
            fig, ax = plt.subplots(nrows=1, ncols=2, figsize=(6, 6), layout='tight')
        else:
            ax = fig.subplots(1,2)

        self.plot_2D_image(ax=ax[0])

        # Default limits, might need adjustment based on data
        ax[0].set_ylim(0, 1.5)
        ax[0].set_xlim(np.min(self.qxy), np.max(self.qxy))

        # Cut lines
        ax[0].hlines([0.01, 0.3], 1.2, 1.6, linestyle='--', alpha=0.8, color='C0')
        ax[0].hlines([0.5, 0.95], 1.2, 1.6, linestyle='--', alpha=0.8, color='C1')

        self.plot_qxy_cut(0.01, 0.3, ax=ax[1])
        self.plot_qxy_cut(0.5, 0.95, ax=ax[1])

        fig.suptitle('GID : Sample {}, Scan {}, Pi = {} mN/m'.format(self.sample_name, self.scans, self.Pi))

        if save:
            print('Saving standard GID plot.')
            self._save_figure(fig, 'quick_analysis')

        return fig, ax

    def _check_saving_dir(self):
        """
        Check if the saving directory is set; if not, set a default based on the current working directory and sample name.
        """
        if not self.saving_dir:
            safe_sample = sanitize_filename_component(self.sample_name, default="sample")
            self.saving_dir = safe_join(os.getcwd(), safe_sample)


    def _ensure_sample_dir(self):
        """
        Ensure the saving directory exists, creating it if necessary.
        """
        try:
            os.makedirs(self.saving_dir, exist_ok=True)
        except OSError as e:
            print('Saving directory is impossible: ', e)

    def _save_figure(self, fig, suffix):
        """
        Helper method to save a matplotlib figure.

        Args:
            fig (matplotlib.figure.Figure): The figure object to save.
            suffix (str): Suffix to append to the filename.
        """
        self._ensure_sample_dir()
        safe_sample = sanitize_filename_component(self.sample_name, default="sample")
        safe_suffix = sanitize_filename_component(suffix, default="plot")
        fname = 'GID_{}_scan_{}_{}.png'.format(safe_sample, self.scans, safe_suffix)
        filename = safe_join(self.saving_dir, fname)
        fig.savefig(filename, dpi=200)

    # --- New Features ---

    def fit_profile(self, x, y, model='gaussian', background='linear', limits=None, **kwargs):
        """
        Fit a profile to the specified model with background using lmfit.

        Args:
            x (np.ndarray): The independent variable array (e.g., q).
            y (np.ndarray): The dependent variable array (e.g., Intensity).
            model (str, optional): The peak model to use. Options are 'gaussian',
                'lorentzian', 'voigt', 'pseudo_voigt'. Defaults to 'gaussian'.
            background (str, optional): The background model. Options are 'linear',
                'constant', or None. Defaults to 'linear'.
            limits (tuple, optional): A tuple (min, max) to restrict the fitting range.
                Defaults to None (use full range).
            **kwargs: Additional keyword arguments passed to `mod.fit`.

        Returns:
            lmfit.model.ModelResult: The result of the fit.

        Raises:
            ValueError: If an unknown model is specified.
        """

        # Apply limits
        if limits:
            mask = (x >= limits[0]) & (x <= limits[1])
            x_fit = x[mask]
            y_fit = y[mask]
        else:
            x_fit = x
            y_fit = y

        # Select model
        if model == 'gaussian':
            peak = GaussianModel(prefix='peak_')
        elif model == 'lorentzian':
            peak = LorentzianModel(prefix='peak_')
        elif model == 'voigt':
            peak = VoigtModel(prefix='peak_')
        elif model == 'pseudo_voigt':
            peak = PseudoVoigtModel(prefix='peak_')
        else:
            raise ValueError(f"Unknown model: {model}")

        # Select background
        if background == 'linear':
            bg = LinearModel(prefix='bg_')
        elif background == 'constant':
            bg = ConstantModel(prefix='bg_')
        else:
            bg = None

        if bg:
            mod = peak + bg
        else:
            mod = peak

        params = mod.make_params()

        # Initial guesses
        if background == 'linear':
            slope = (y_fit[-1] - y_fit[0]) / (x_fit[-1] - x_fit[0])
            intercept = y_fit[0] - slope * x_fit[0]
            params['bg_slope'].set(value=slope)
            params['bg_intercept'].set(value=intercept)
        elif background == 'constant':
            params['bg_c'].set(value=np.min(y_fit))

        # Peak guess
        # We use lmfit's guess but try to be smart about background
        # If we have background, subtracting it before guessing might be better,
        # but simpler is to let lmfit guess on raw data and hope it works or overwrite bg params.
        # Actually peak.guess(y, x=x) often does a good job finding the peak even with background,
        # but it resets all params in the model if called on the composite model?
        # No, peak.guess returns a Parameters object.

        # Strategy: guess peak params using peak.guess, update params.
        peak_params = peak.guess(y_fit, x=x_fit)
        params.update(peak_params)

        result = mod.fit(y_fit, params, x=x_fit, **kwargs)

        return result

    def analyze_peak(self, x, y, model='voigt', background='linear', limits=None, save=False, filename_prefix='fit_result', **kwargs):
        """
        Wrapper for fit_profile to perform analysis, plotting, and saving.

        Args:
            x (np.ndarray): The independent variable array.
            y (np.ndarray): The dependent variable array.
            model (str, optional): Fitting model. Defaults to 'voigt'.
            background (str, optional): Background model. Defaults to 'linear'.
            limits (tuple, optional): Fitting limits (min, max). Defaults to None.
            save (bool, optional): Whether to save plots and reports. Defaults to False.
            filename_prefix (str, optional): Prefix for saved files. Defaults to 'fit_result'.
            **kwargs: Extra arguments for fit_profile or lmfit.

        Returns:
            lmfit.model.ModelResult: The result object from `fit_profile`.
        """
        print(f"Fitting {model} profile...")
        result = self.fit_profile(x, y, model=model, background=background, limits=limits, **kwargs)

        #print(result.fit_report())

        # Plot
        fig, ax = plt.subplots(1,1,figsize=(6,6), layout='tight')

        ax.plot(x, y, 'o', label='Data', markersize=4, alpha=0.6)

        if limits:
            mask = (x >= limits[0]) & (x <= limits[1])
            x_fit = x[mask]
            ax.plot(x_fit, result.best_fit, 'r-', label='Fit', linewidth=3)
            ax.axvline(limits[0], color='k', linestyle='--', alpha=0.3)
            ax.axvline(limits[1], color='k', linestyle='--', alpha=0.3)
            fit_line = np.array([x_fit, result.best_fit])
        else:
            ax.plot(x, result.best_fit, 'r-', label='Fit', linewidth=2)
            fit_line = np.array([x, result.best_fit])

        ax.legend()
        ax.set_xlabel('q')
        ax.set_ylabel('Intensity')
        ax.set_title(f'{model.capitalize()} Peak Fit')

        if save:
            self._ensure_sample_dir()
            safe_prefix = sanitize_filename_component(filename_prefix, default="fit_result")
            safe_sample = sanitize_filename_component(self.sample_name, default="sample")
            base_name = f"{safe_prefix}_{safe_sample}"

            fig_name = safe_join(self.saving_dir, f"{base_name}.png")
            fig.savefig(fig_name, dpi=100)
            print(f"Graph saved to {fig_name}")

            txt_name = safe_join(self.saving_dir, f"{base_name}.txt")
            with open(txt_name, 'w') as f:
                f.write(result.fit_report())
                f.write('\n __________________________\n')
                np.savetxt(f, fit_line.T)
            print(f"Fit parameters saved to {txt_name}")

        return result

    def save_image_h5(self, filename=None):
        """
        Save the 2D image data to an HDF5 file in q-coordinates.

        This saves the intensity map, qxy axis, and qz axis, along with metadata.

        Args:
            filename (str, optional): The name of the file to save. If None, it is auto-generated.
        """
        if filename is None:
            self._ensure_sample_dir()
            safe_sample = sanitize_filename_component(self.sample_name, default="sample")
            filename = safe_join(self.saving_dir, f'GID_{safe_sample}_2D.h5')

        try:
            with h5py.File(filename, 'a') as hf:
                scan = hf.create_group(str(self.scans))

                scan.create_dataset('intensity', data=self.data_gap, compression='lzf')
                scan.create_dataset('qxy', data=self.qxy)
                scan.create_dataset('qz', data=self.qz)

                    # Add metadata
                scan.attrs['sample_name'] = self.sample_name
                scan.attrs['pi'] = self.Pi
                scan.attrs['scans'] = self.scans
                scan.attrs['energy'] = self.energy
                scan.attrs['alpha_i'] = self.alpha_i
                print(f"2D image saved to {filename}")
        except Exception as e:
            print(f"Scan already processed and saved to h5: {e}")

    def save_image_dat(self, filename=None):
        """
        Save the intensity map, qxy axis, and qz axis.

        Args:
            filename (str, optional): The name of the file to save. If None, it is auto-generated.
        """

        if filename is None:
            self._ensure_sample_dir()
            safe_sample = sanitize_filename_component(self.sample_name, default="sample")
            filename = safe_join(self.saving_dir, f'GID_{safe_sample}_scan_{self.scans}_2D.dat')

        qxy_size = len(self.qxy)
        qz_size = len(self.qz)

        qxy_out = np.repeat(self.qxy, qz_size)
        qz_out = np.tile(self.qz, qxy_size)
        image_out = np.ravel(self.data_gap)

        out = np.column_stack((qxy_out, qz_out, image_out))
        try:
            np.savetxt(filename, out)
            print(f"2D image saved to {filename}")
        except Exception as e:
            print(f"Error saving GID image as .dat file: {e}")

    @staticmethod
    def line_step(x, slope, intercept, step_pos, step):
        return intercept + x * slope + np.where(x > step_pos, step, 0.0)

    @staticmethod
    def line_step_fitting(pars, x, data = None):
        # unpack parameters: extract .value attribute for each parameter
        parvals = pars.valuesdict()
        slope = parvals['slope']
        intercept = parvals['intercept']
        step = parvals['step']
        step_pos = parvals['step_pos']

        model = intercept + x * slope + np.where(x > step_pos, step, 0.0)

        if data is None:
            return model
        return (model - data)

    @staticmethod
    def calibrate_mythen(filename, scanN, plot=True):

        detector_name = 'mythen2'
        angle_name = 'gam'

        print('Calibrating Mythen from scan #{}'.format(scanN))
        try:
            with h5py.File(filename, "r") as f:
                mythen = GID._get_required_dataset(f, f"{scanN}.1/measurement/{detector_name}")[()]
                angle = GID._get_required_dataset(f, f"{scanN}.1/measurement/{angle_name}")[()]

        except Exception as e:
            print(f"Error loading scan {scanN}: {e}")
            raise

        beam_pos = np.argmax(mythen, axis=1)
        beam_int = np.max(mythen, axis=1)
        beam_pos = np.ma.masked_array(beam_pos, np.array(beam_int) < 2 * np.mean(mythen))

        gap_cen = (min(angle[~beam_pos.mask]) + max(angle[~beam_pos.mask])) / 2

        fit_params = lmfit.create_params(slope=-170, intercept=10000, step=100, step_pos=gap_cen)

        out = lmfit.minimize(GID.line_step_fitting, fit_params, args=(angle[~beam_pos.mask],),
                             kws={'data': beam_pos[~beam_pos.mask]})

        if plot:
            fig, ax = plt.subplots(1,1, figsize = (6,3), layout='tight')
            ax.plot(angle, beam_pos, 'o', alpha = 0.2)
            ax.plot(angle, GID.line_step_fitting(out.params, angle))

            ax.set_xlabel('gam, degree')
            ax.set_ylabel('beam position, px')
            ax.set_xlim(np.min(angle[~beam_pos.mask]), np.max(angle[~beam_pos.mask]))
            ax.set_ylim(np.min(beam_pos[~beam_pos.mask]), np.max(beam_pos[~beam_pos.mask]))

            ax.text(34, 500, f"PPD = {-out.params['slope'].value:.2f}, \nmythen_gap = {int(out.params['step'].value)}")
            if isinstance(plot, str):
                fig.savefig(plot)
                plt.close(fig)
            else:
                plt.show()

        ppd = float(np.round(-out.params['slope'].value, 3))
        gap = int(out.params['step'].value)

        return ppd, gap

