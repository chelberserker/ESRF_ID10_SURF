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
    def _find_best_step_split(r, a_left, a_right, xs, tau, loss_fn="msac"):
        """
        Find the globally optimal split index in sorted ``xs`` separating a left
        segment (intercept ``a_left``) from a right segment (intercept ``a_right``)
        in O(N) time using prefix/suffix cumulative bounded losses.
        """
        u_left = (r - a_left) / tau
        u_right = (r - a_right) / tau
        if loss_fn == "arctan":
            loss_left = np.arctan(u_left ** 2)
            loss_right = np.arctan(u_right ** 2)
        else:
            loss_left = np.minimum(u_left ** 2, 1.0)
            loss_right = np.minimum(u_right ** 2, 1.0)

        prefix_left = np.cumsum(loss_left)
        suffix_right = np.cumsum(loss_right[::-1])[::-1]
        total_loss = prefix_left[:-1] + suffix_right[1:]
        best_k = int(np.argmin(total_loss))
        best_loss = float(total_loss[best_k])
        step_pos = 0.5 * (float(xs[best_k]) + float(xs[best_k + 1]))
        return best_k, step_pos, best_loss

    @staticmethod
    def _fit_line_step_robust(x, y, detector_pixels=None, inlier_tol=5.0, n_trials=400, min_slope=1.0):
        """
        Outlier-robust fit of the piecewise-linear Mythen2 calibration model:
            y(x) = intercept + slope * x + step * (x > step_pos)

        Uses a deterministic MSAC (M-estimator Sample Consensus) search with
        exact O(N) profile optimization of ``step_pos``, followed by iterative
        Huber/soft-L1 refinement (``scipy.optimize.least_squares`` via lmfit)
        and MAD residual clipping.

        Returns:
            Tuple[lmfit.MinimizerResult, np.ndarray]:
                - ``out``: lmfit MinimizerResult containing fitted parameters.
                - ``inlier_mask``: boolean array (same order as input ``x``)
                  indicating points retained as inliers.
        """
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        n = len(x)
        if n < 4:
            raise ValueError(f"Need at least 4 valid points to fit Mythen2 calibration, got {n}.")

        order = np.argsort(x)
        xs = x[order]
        ys = y[order]

        x_span = float(xs[-1] - xs[0])
        if x_span <= 0:
            raise ValueError("Calibration angle array has zero span.")

        tau = float(inlier_tol)
        rng = np.random.default_rng(42)

        # Build candidate (i, j) point pairs likely to lie on the same detector module:
        # Pool A: pairs within the same half of detector pixels (module 0 vs module 1)
        # Pool B: pairs within 45% of the scan x-range (works even if step isn't centered)
        mid_y = float(detector_pixels) / 2.0 if detector_pixels is not None else float(np.median(ys))
        low_idx = np.flatnonzero(ys < mid_y)
        high_idx = np.flatnonzero(ys >= mid_y)

        cand_i = []
        cand_j = []
        for pool in (low_idx, high_idx):
            if len(pool) >= 2:
                k_samples = min(n_trials // 4, len(pool) * (len(pool) - 1) // 2)
                if k_samples > 0:
                    p1 = rng.choice(pool, size=k_samples, replace=True)
                    p2 = rng.choice(pool, size=k_samples, replace=True)
                    valid_pair = (p1 != p2) & (np.abs(xs[p2] - xs[p1]) > 0.02 * x_span)
                    cand_i.append(p1[valid_pair])
                    cand_j.append(p2[valid_pair])

        # General pool across full dataset
        p1 = rng.integers(0, n, size=n_trials)
        p2 = rng.integers(0, n, size=n_trials)
        dx = np.abs(xs[p2] - xs[p1])
        valid_pair = (p1 != p2) & (dx > 0.02 * x_span) & (dx < 0.45 * x_span)
        cand_i.append(p1[valid_pair])
        cand_j.append(p2[valid_pair])

        if cand_i:
            all_i = np.concatenate(cand_i)
            all_j = np.concatenate(cand_j)
        else:
            all_i = np.array([0], dtype=int)
            all_j = np.array([n - 1], dtype=int)

        # Fallback if very few points meant random sampling missed distinct pairs
        if len(all_i) == 0:
            all_i = np.arange(0, n - 1, dtype=int)
            all_j = np.arange(1, n, dtype=int)

        # Phase 1: Deterministic MSAC over candidate slopes + exact 1D mode for second module
        best_loss = np.inf
        best_init = None  # (slope, intercept, step, step_pos)

        for i, j in zip(all_i, all_j):
            dx_ij = xs[j] - xs[i]
            if abs(dx_ij) < 1e-9:
                continue
            slope = float((ys[j] - ys[i]) / dx_ij)
            # Reject flat horizontal lines (e.g. persistent hot pixel at constant channel)
            if abs(slope) < min_slope:
                continue

            r = ys - slope * xs
            a1 = float(r[i])
            in1 = np.abs(r - a1) <= tau
            if int(np.sum(in1)) < 2:
                continue

            # Refine a1 to median of cluster 1
            a1 = float(np.median(r[in1]))
            in1 = np.abs(r - a1) <= tau
            rem = ~in1

            if np.any(rem):
                # Exact O(M log M) 1D mode search of width 2*tau for the second module
                r_rem_sorted = np.sort(r[rem])
                right_idx = np.searchsorted(r_rem_sorted, r_rem_sorted + 2.0 * tau, side="right")
                counts = right_idx - np.arange(len(r_rem_sorted))
                best_start = int(np.argmax(counts))
                best_end = int(right_idx[best_start])
                a2 = float(np.median(r_rem_sorted[best_start:best_end]))
            else:
                a2 = a1

            # Evaluate both orientations (a1 left / a2 right, and vice versa)
            for a_left, a_right in ((a1, a2), (a2, a1)):
                _, x0, loss = GID._find_best_step_split(r, a_left, a_right, xs, tau, loss_fn="msac")
                if loss < best_loss:
                    best_loss = loss
                    best_init = (slope, a_left, a_right - a_left, x0)

        if best_init is None:
            # Ultimate fallback if all sampled slopes were near zero
            slope0 = float((ys[-1] - ys[0]) / x_span)
            intercept0 = float(np.median(ys - slope0 * xs))
            best_init = (slope0, intercept0, 0.0, float(0.5 * (xs[0] + xs[-1])))

        slope, intercept, step, step_pos = best_init

        # Phase 2: Iterative soft-L1 refinement alternating continuous solve & exact step_pos update
        def _fit_fixed_step_pos(x_sub, y_sub, s0, b0, st0, x0, f_scale):
            params = lmfit.create_params(
                slope={"value": s0},
                intercept={"value": b0},
                step={"value": st0},
                step_pos={"value": x0, "vary": False},
            )
            return lmfit.minimize(
                GID.line_step_fitting,
                params,
                args=(x_sub,),
                kws={"data": y_sub},
                method="least_squares",
                loss="soft_l1",
                f_scale=f_scale,
            )

        res = ys - GID.line_step(xs, slope, intercept, step_pos, step)
        inliers_sorted = np.abs(res) <= tau
        if int(np.sum(inliers_sorted)) < 4:
            inliers_sorted = np.ones(n, dtype=bool)

        for _ in range(3):
            mad = float(np.median(np.abs(res[inliers_sorted])))
            sigma = max(1.4826 * mad, 0.5)
            # Fit on current inliers with soft_l1 so high-leverage edge outliers cannot bias the slope
            out = _fit_fixed_step_pos(
                xs[inliers_sorted],
                ys[inliers_sorted],
                slope,
                intercept,
                step,
                step_pos,
                f_scale=sigma,
            )
            slope = float(out.params["slope"].value)
            intercept = float(out.params["intercept"].value)
            step = float(out.params["step"].value)

            # Re-optimize step_pos globally using bounded redescending arctan loss
            r = ys - slope * xs
            _, step_pos, _ = GID._find_best_step_split(
                r, intercept, intercept + step, xs, max(2.0 * sigma, 2.0), loss_fn="arctan"
            )
            res = ys - GID.line_step(xs, slope, intercept, step_pos, step)
            mad = float(np.median(np.abs(res[inliers_sorted])))
            sigma = max(1.4826 * mad, 0.5)
            new_inliers = np.abs(res) <= max(3.5 * sigma, 2.0)
            if int(np.sum(new_inliers)) >= 4:
                inliers_sorted = new_inliers

        # Center step_pos cleanly in the gap between left and right inliers when both exist
        left_in = xs[inliers_sorted & (xs <= step_pos)]
        right_in = xs[inliers_sorted & (xs > step_pos)]
        if len(left_in) > 0 and len(right_in) > 0:
            step_pos = 0.5 * (float(left_in.max()) + float(right_in.min()))

        # Final robust fit on clean inliers (soft_l1 protects against any borderline edge-clipped points)
        mad_final = float(np.median(np.abs(res[inliers_sorted])))
        f_scale_final = max(1.4826 * mad_final, 0.5)
        out = _fit_fixed_step_pos(
            xs[inliers_sorted],
            ys[inliers_sorted],
            slope,
            intercept,
            step,
            step_pos,
            f_scale=f_scale_final,
        )

        # Map inlier mask back to original input order
        inlier_mask = np.zeros(n, dtype=bool)
        inlier_mask[order] = inliers_sorted
        return out, inlier_mask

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

        mythen = np.asarray(mythen, dtype=float)
        angle = np.asarray(angle, dtype=float)
        if mythen.ndim != 2 or angle.ndim != 1 or len(angle) != mythen.shape[0]:
            raise ValueError(
                f"Expected Mythen 1D-detector scan array of shape (n_points, n_pixels) "
                f"aligned with 1D angle array, got {mythen.shape} and {angle.shape}."
            )

        beam_pos = np.argmax(mythen, axis=1).astype(float)
        beam_int = np.max(mythen, axis=1)

        # Robust per-frame peak-above-background detection (immune to cosmic-ray mean inflation)
        finite_mask = np.isfinite(angle) & np.isfinite(beam_int)
        frame_med = np.median(mythen, axis=1)
        frame_mad = np.median(np.abs(mythen - frame_med[:, np.newaxis]), axis=1)
        snr_mask = finite_mask & (beam_int > frame_med + np.maximum(5.0 * 1.4826 * frame_mad, 1e-12))

        global_med = float(np.median(mythen))
        if global_med > 0:
            snr_mask &= (beam_int > 2.0 * global_med)

        # Reject faint stray-photon frames (e.g. inside the physical module gap on photon-counting detectors)
        valid_mask = snr_mask
        if np.any(snr_mask):
            ref_int = float(np.percentile(beam_int[snr_mask], 80))
            strong_mask = snr_mask & (beam_int >= 0.05 * ref_int)
            if int(np.sum(strong_mask)) >= 6:
                valid_mask = strong_mask

        if int(np.sum(valid_mask)) < 4:
            raise ValueError(f"Not enough valid beam frames found in scan #{scanN} for Mythen calibration.")

        valid_angle = angle[valid_mask]
        valid_pos = beam_pos[valid_mask]

        out, valid_inliers = GID._fit_line_step_robust(
            valid_angle,
            valid_pos,
            detector_pixels=mythen.shape[1],
        )

        # Build full-length inlier / outlier masks for plotting
        inlier_mask = np.zeros(len(angle), dtype=bool)
        inlier_mask[valid_mask] = valid_inliers
        outlier_mask = valid_mask & (~inlier_mask)

        ppd = float(np.round(-out.params['slope'].value, 3))
        gap = int(np.round(out.params['step'].value))

        if plot:
            fig, ax = plt.subplots(1, 1, figsize=(6, 3), layout='tight')
            ax.plot(angle[inlier_mask], beam_pos[inlier_mask], 'o', alpha=0.4, label='Inliers')
            if np.any(outlier_mask):
                ax.plot(angle[outlier_mask], beam_pos[outlier_mask], 'rx', alpha=0.7, label='Outliers')

            sort_idx = np.argsort(angle)
            ax.plot(angle[sort_idx], GID.line_step_fitting(out.params, angle[sort_idx]), '-', label='Fit')

            ax.set_xlabel('gam, degree')
            ax.set_ylabel('beam position, px')

            x_in = angle[inlier_mask]
            y_in = beam_pos[inlier_mask]
            x_pad = 0.05 * max(float(np.ptp(x_in)), 1e-6)
            y_pad = 0.05 * max(float(np.ptp(y_in)), 1.0)
            ax.set_xlim(float(np.min(x_in)) - x_pad, float(np.max(x_in)) + x_pad)
            ax.set_ylim(float(np.min(y_in)) - y_pad, float(np.max(y_in)) + y_pad)
            ax.legend(loc='upper right', fontsize='small')

            ax.text(
                0.04,
                0.08,
                f"PPD = {ppd:.2f}\nmythen_gap = {gap}",
                transform=ax.transAxes,
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8),
            )
            if isinstance(plot, str):
                fig.savefig(plot)
                plt.close(fig)
            else:
                plt.show()

        return ppd, gap

