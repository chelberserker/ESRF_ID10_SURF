import sys
import os
import unittest
from unittest.mock import MagicMock, patch

# Mock dependencies that might be missing
sys.modules["orsopy"] = MagicMock()
sys.modules["orsopy.fileio"] = MagicMock()
sys.modules["h5py"] = MagicMock()
sys.modules["lmfit"] = MagicMock()
sys.modules["lmfit.models"] = MagicMock()

# Add src to path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../src')))

import ESRF_ID10_SURF.cli
import ESRF_ID10_SURF.gui

class TestInterface(unittest.TestCase):
    
    @patch('ESRF_ID10_SURF.cli.XRR')
    @patch('ESRF_ID10_SURF.cli.GID')
    def test_cli_xrr_yaml(self, MockGID, MockXRR):
        from ESRF_ID10_SURF.cli import main
        from unittest.mock import mock_open
        
        # Mock config content
        config = {
            'filename': 'test.h5',
            'mode': 'xrr',
            'scans': '1,2,3',
            'save': {
                'dat': True,
                'orso': True,
                'owner': 'ESRF',
                'creator': 'opid10'
            },
            'xrr': {
                'alpha_i': 'mu',
                'px0': 404,
                'py0': 165
            }
        }
        
        test_args = ['cli.py', 'config.yaml']
        
        with patch.object(sys, 'argv', test_args):
            with patch('os.path.exists', return_value=True):
                 with patch('ESRF_ID10_SURF.cli.open', new_callable=mock_open) as mock_file:
                     with patch('ESRF_ID10_SURF.cli.yaml.safe_load', return_value=config):
                        main()
        
        MockXRR.assert_called_with('test.h5', [1, 2, 3], alpha_i_name='mu', monitor_name='ionch2', PX0=404, PY0=165)
        instance = MockXRR.return_value
        instance.save_reflectivity.assert_any_call(format='dat')
        instance.save_reflectivity.assert_any_call(format='orso', owner='ESRF', creator='opid10')

    @patch('ESRF_ID10_SURF.cli.XRR')
    @patch('ESRF_ID10_SURF.cli.GID')
    def test_cli_xrr_alphai(self, MockGID, MockXRR):
        from ESRF_ID10_SURF.cli import main
        from unittest.mock import mock_open
        
        config = {
            'filename': 'test.h5',
            'mode': 'xrr',
            'scans': '1',
            'xrr': {
                'alpha_i': 'chi'
            }
        }
        
        test_args = ['cli.py', 'config.yaml']
        
        with patch.object(sys, 'argv', test_args):
            with patch('os.path.exists', return_value=True):
                 with patch('ESRF_ID10_SURF.cli.open', new_callable=mock_open) as mock_file:
                     with patch('ESRF_ID10_SURF.cli.yaml.safe_load', return_value=config):
                        main()
        
        MockXRR.assert_called_with('test.h5', [1], alpha_i_name='chi', monitor_name='mon', PX0=404, PY0=165)

    @patch('ESRF_ID10_SURF.cli.XRR')
    @patch('ESRF_ID10_SURF.cli.GID')
    def test_cli_xrr_zscan(self, MockGID, MockXRR):
        from ESRF_ID10_SURF.cli import main
        from unittest.mock import mock_open
        
        config = {
            'filename': 'test.h5',
            'mode': 'xrr',
            'scans': '1,2',
            'xrr': {
                'z_scan': '10',
                'sample_size': 2.0,
                'beam_size': 20.0,
                'alpha_i': 'mu',
                'px0': 500,
                'py0': 200
            }
        }
        
        test_args = ['cli.py', 'config.yaml']
        
        with patch.object(sys, 'argv', test_args):
            with patch('os.path.exists', return_value=True):
                 with patch('ESRF_ID10_SURF.cli.open', new_callable=mock_open) as mock_file:
                     with patch('ESRF_ID10_SURF.cli.yaml.safe_load', return_value=config):
                        main()
        
        # Check instantiation: once for main scans, once for z-scan
        # In CLI: processor = XRR(scans), then z_processor = XRR(z_scans)
        MockXRR.assert_any_call('test.h5', [1, 2], alpha_i_name='mu', monitor_name='ionch2', PX0=500, PY0=200)
        MockXRR.assert_any_call('test.h5', [10], alpha_i_name='zgH', monitor_name='ionch2', PX0=500, PY0=200)
        
    @patch('ESRF_ID10_SURF.cli.XRR')
    @patch('ESRF_ID10_SURF.cli.GID')
    def test_cli_batch_xrr_gid(self, MockGID, MockXRR):
        from ESRF_ID10_SURF.cli import main
        from unittest.mock import mock_open
        
        config = {
            'instrument': 'id10-surf',
            'visit': {
                'user': 'TestUser'
            },
            'setup_xrr': {
                'PX0': 400,
                'PY0': 300,
                'monitor_name': 'ionch2',
                'sample_size': 1.5,
                'beam_size': 12.0
            },
            'setup_gid': {
                'PX0': 50
            },
            'xrr': [
                {
                    'file': 'file1.h5',
                    'scans': [1, {'zgH': 10, 'refl': "20,21"}]
                }
            ],
            'gid': [
                {
                    'file': 'file2.h5',
                    'scans': [100, 101]
                }
            ]
        }
        
        test_args = ['cli.py', 'processing_CLI.yaml']
        
        with patch.object(sys, 'argv', test_args):
            with patch('os.path.exists', return_value=True):
                 with patch('ESRF_ID10_SURF.cli.open', new_callable=mock_open) as mock_file:
                     with patch('ESRF_ID10_SURF.cli.yaml.safe_load', return_value=config):
                        main()
        
        # Verify XRR calls
        # 1. Simple scan 1
        MockXRR.assert_any_call('file1.h5', [1], alpha_i_name='mu', monitor_name='ionch2', PX0=400, PY0=300)
        
        # 2. Z-scan normalized scans 20,21
        MockXRR.assert_any_call('file1.h5', [20, 21], alpha_i_name='mu', monitor_name='ionch2', PX0=400, PY0=300)
        
        # Check Z-scan instantiation
        MockXRR.assert_any_call('file1.h5', [10], alpha_i_name='zgH', monitor_name='ionch2', PX0=400, PY0=300)
        
        # Check normalization call
        instance = MockXRR.return_value
        called_correction = False
        for call in instance.apply_auto_corrections.mock_calls:
             if call.kwargs.get('sample_size') == 1.5 and call.kwargs.get('beam_size') == 12.0:
                called_correction = True
        self.assertTrue(called_correction, "Batch XRR normalization not called correctly")
        
        # Verify GID calls
        # Should be called with [100, 101]
        MockGID.assert_any_call('file2.h5', [100, 101])
        MockGID.return_value.save_image_h5.assert_called()

        
    @patch('ESRF_ID10_SURF.cli.XRR')
    @patch('ESRF_ID10_SURF.cli.GID')
    def test_cli_gid(self, MockGID, MockXRR):
        from ESRF_ID10_SURF.cli import main
        from unittest.mock import mock_open
        
        config = {
            'filename': 'test.h5',
            'mode': 'gid',
            'scans': '10-12',
            'save': {
                'dat': True
            }
        }
        
        test_args = ['cli.py', 'config.yaml']
        
        with patch.object(sys, 'argv', test_args):
            with patch('os.path.exists', return_value=True):
                 with patch('ESRF_ID10_SURF.cli.open', new_callable=mock_open) as mock_file:
                     with patch('ESRF_ID10_SURF.cli.yaml.safe_load', return_value=config):
                        main()
        
        MockGID.assert_called_with('test.h5', [10, 11, 12])
        instance = MockGID.return_value
        instance.save_image_h5.assert_called_once()
    
    @patch('ESRF_ID10_SURF.gui.XRR')
    @patch('ESRF_ID10_SURF.gui.GID')
    @patch('ESRF_ID10_SURF.gui.tk.Tk') # Mock Tk root
    @patch('ESRF_ID10_SURF.gui.tk.Toplevel') 
    @patch('ESRF_ID10_SURF.gui.FigureCanvasTkAgg')
    def test_gui_logic(self, MockCanvas, MockToplevel, MockTk, MockGID, MockXRR):
        from ESRF_ID10_SURF.gui import App
        
        # Instantiate App with mocked Tk
        app = App()
        app.file_path.set("test.h5")
        
        # Test XRR basic (default alpha_i="mu")
        app.mode.set("xrr")
        app.update_ui_state()
        app.xrr_scan_str.set("1,2")
        app.save_dat_var.set(True)
        app.save_orso_var.set(True)
        
        app.ask_orso_metadata = MagicMock(return_value={'owner': 'TestUser', 'creator': 'TestCreator'})
        
        app.process()
        
        # Check if alpha_i_name="mu" (default) was passed
        # Also check defaults for PX0=404, PY0=165
        MockXRR.assert_any_call("test.h5", [1, 2], alpha_i_name="mu", monitor_name='ionch2', PX0=404, PY0=165)
        instance = MockXRR.return_value
        instance.save_reflectivity.assert_any_call(format='dat')
        
        # Test XRR with "chi"
        MockXRR.reset_mock()
        app.xrr_scan_str.set("3")
        app.alpha_i_str.set("chi")
        
        app.process()
        
        MockXRR.assert_any_call("test.h5", [3], alpha_i_name="chi", monitor_name='mon', PX0=404, PY0=165)
        
        # Test XRR with Z-scan and custom PX0/PY0
        MockXRR.reset_mock()
        app.xrr_scan_str.set("1, 2")
        app.z_scan_str.set("10")
        app.sample_size_str.set("1.5")
        app.beam_size_str.set("15.0")
        app.alpha_i_str.set("mu") # Reset to mu
        app.px0_var.set("500")
        app.py0_var.set("200")
        
        app.process()
        
        # Verify Z-scan processing
        MockXRR.assert_any_call("test.h5", [1, 2], alpha_i_name="mu", monitor_name='ionch2', PX0=500, PY0=200)
        MockXRR.assert_any_call("test.h5", [10], alpha_i_name='zgH', monitor_name='ionch2', PX0=500, PY0=200)
        
        called_correction = False
        for call in instance.apply_auto_corrections.mock_calls:
             if call.kwargs.get('sample_size') == 1.5 and call.kwargs.get('beam_size') == 15.0:
                called_correction = True
        self.assertTrue(called_correction, "apply_auto_corrections not called correcty in GUI")
        
        # Test Picker Logic (Simulated)
        # We need to simulate data for the picker
        MockXRR.return_value.data = MagicMock()
        MockXRR.return_value.data.__len__.return_value = 100
        
        
        # Call open_picker
        # Mocking NavigationToolbar2Tk to capture instance
        with patch('ESRF_ID10_SURF.gui.NavigationToolbar2Tk') as MockToolbar:
             toolbar_instance = MockToolbar.return_value
             toolbar_instance.mode = '' # Default empty
             
             # Mock mpl_connect to capture onclick handler
             connection_id = 999
             MockXRR.return_value.show_detector_image.reset_mock()
             
             # We need to capture the onclick function passed to mpl_connect.
             # However, fig.canvas is created inside open_picker.
             # We can't easily capture the local 'onclick' function unless we inspect calls to mpl_connect.
             # But 'onclick' is defined *inside* open_picker.
             
             # Let's just run it and assume it sets up callback.
             # To verify the logic *inside* onclick, we would need to invoke it.
             # But we can't invoke local function from here easily without detailed introspection or refactoring.
             
             # Easier approach: Refactor open_picker to accept optional toolbar or use a helper for onclick? 
             # No, for now let's just assert that toolbar was created and verify the flow doesn't crash.
             # Testing the *if toolbar.mode* logic specifically might require unit testing the 'onclick' function
             # if returned or exposed. Since it's local, it is hard to test in this integration-style test.
             
             # Alternative: Mock FigureCanvasTkAgg and intercept mpl_connect args.
             with patch('ESRF_ID10_SURF.gui.FigureCanvasTkAgg') as MockCanvas:
                 mock_fig = MagicMock()
                 mock_canvas_instance = MockCanvas.return_value
                 # fig created inside.
                 # We can't easily replace the fig created inside unless we patch plt.Figure
                 with patch('ESRF_ID10_SURF.gui.plt.Figure', return_value=mock_fig):
                     app.open_picker()
                     
                     # Extract onclick handler
                     args, _ = mock_fig.canvas.mpl_connect.call_args
                     event_name, onclick_handler = args
                     
                     # Test: Mode is 'zoom rect' -> Should return early
                     toolbar_instance.mode = 'zoom rect'
                     mock_event = MagicMock()
                     onclick_handler(mock_event)
                     # Assert nothing happened (e.g. top.destroy / messagebox not called)
                     # We can verify messagebox was not called.
                     # We need to mock messagebox
                     with patch('tkinter.messagebox.showinfo') as mock_info:
                         onclick_handler(mock_event)
                         mock_info.assert_not_called()
                         
                         # Test: Mode is '' -> Should pick
                         toolbar_instance.mode = ''
                         mock_event.inaxes = mock_fig.add_subplot(111) # Dummy axes check?
                         # onclick expects event.inaxes == ax. We need 'ax'.
                         # 'ax' is local in open_picker.
                         # But we can assume it works if we mock event.inaxes to be the same object? 
                         # No, 'ax' is local. 
                         # Actually we can't equal 'ax' to 'event.inaxes' easily because 'ax' is hidden.
                         # BUT: If we mock plt.Figure, then ax = fig.add_subplot(111) is a mock.
                         # So we can get that mock from our mock_fig!
                         
                         mock_ax = mock_fig.add_subplot.return_value
                         mock_event.inaxes = mock_ax
                         mock_event.xdata = 100
                         mock_event.ydata = 200
                         
                         # Since app.px0_var is real, we can check it updates.
                         app.px0_var.set("0")
                         onclick_handler(mock_event)
                         self.assertEqual(app.px0_var.get(), "100")
                         
             MockXRR.return_value.show_detector_image.assert_called()
        
        # Test process GID
        app.mode.set("gid")
        app.update_ui_state()
        app.gid_scan_str.set("99")
        app.save_dat_var.set(True)
        
        app.process()
        
        MockGID.assert_called_with("test.h5", [99])
        instance_g = MockGID.return_value
        instance_g.save_image_h5.assert_called()

if __name__ == '__main__':
    unittest.main()
