# recording_profiles/base.py
from abc import ABC, abstractmethod
from pathlib import Path
import json
import hashlib
import os

from config import RAW_DATA_PATH
from .metadata import load_session_metadata
from .sorting_plots import plot_sorting

class RecordingProfile(ABC):
    def __init__(self, session: str, probe_id: int, protocol_path: str):
        self.session = session
        self.probe_id = probe_id
        self.protocol_path = protocol_path
        self.num_channels = None
        self.protocol = None
        self.data_path = None
        self.metadata = None
        self.probe_path = None
        self.preprocess_hash = None
        self.preprocess_path = None
        self.motion_hash = None
        self.motion_params = None
        self.shake_path = None
        self.shake_hash = None
        self.shake_params = None
        self.sparse_hash = None
        self.trim_path = None
        self.trim_hash = None
        self.trim_params = None
        self.sorter_path = None
        self.sorter_hash = None
        self.sorter_params = None
        self.full_hash = None
        self.short_hash = None
        self.analyzer_path = None
        self.metrics_path = None
        self.tbl_path = None
        self.figs_path = None
        self.crop_startSec = 0
        self.crop_endSec = None
        self.suggested_endSec = None

    def load_metadata(self):
        """Load metadata.json for this session (see pipeline/metadata.py)."""
        self.metadata = load_session_metadata(Path(RAW_DATA_PATH) / self.session)

    def load_protocol(self):
        """Load protocol parameters."""
        with open(self.protocol_path, 'r') as f:
            self.protocol = json.load(f)

    @abstractmethod
    def prep_session_data(self):
        """Check and prepare raw data for processing."""
        return self

    @abstractmethod
    def preprocessing(self):
        """Applying preprocessing to raw recording."""
        pass
    
    @abstractmethod
    def shake_trimming(self):
        """Rejects segements of recording where motion exceeds stability threshold."""
        pass
    
    @abstractmethod
    def spike_sorting(self):
        """Applying spike sorting to preprocessed recording."""
        pass
    
    @abstractmethod
    def postprocessing(self):
        """Applying postprocessing."""
        pass
    
    @abstractmethod
    def quality_metrics(self):
        """Calculate quality metrics from sorting_analyzer."""
        pass
    
    def sorting_plots(self):
        """Sorting quality plots for the whole probe and for each cluster (after postprocessing)."""
        if self.analyzer_path is None:
            print("This probe has no SpikeInterface sorting, so there is nothing to plot")
            return

        p = self.probe_id
        title = (f"{self.session} --- {self.metadata['probe_label'][p]}   |   "
                 f"{self.metadata['hardware_config'][p]}, {self.metadata['probe_config'][p]}: "
                 f"depth = {self.metadata['probe_depth_mm'][p]}mm, grid hole = {self.metadata['probe_gridHole'][p]}")
        plot_sorting(self.analyzer_path, self.sorter_path, self.metrics_path, self.figs_path, title,
                     n_workers=int(os.environ.get("SLURM_CPUS_PER_TASK", "8")))

    @abstractmethod
    def post_widgets(self, job_id=0, n_chunks=1):
        """Plotting post-pipeline plots with widgets."""
        pass
    
