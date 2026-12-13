"""Load the immutable source consumer shipped with a newly bound task."""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path
from types import FunctionType

import yaml

FILES = frozenset({'unified-job-runtime.py', 'unified-job-sources.py', 'prepared-reference-contract.py'})
RESULT_FILES = FILES | {'unified-example-results.py', 'unified-result-runtime.py', 'reference-rna-categories.py',
                       'ev-result-annotations.py', 'reference-gene-labels.py', 'reference-coordinate-labels.py'}


def consumer(directory, config=None):
    directory = Path(directory).resolve()
    if config is None:
        path = directory/'config.yaml'
        config = yaml.safe_load(path.read_text()) if path.is_file() else {}
    if 'web_source_binding' not in config:
        if config.get('web_provenance', {}).get('template'):
            raise ValueError('Bound task lacks its saved reference source record')
        return None
    root = verified_runtime(directory, config)
    runtime = config['web_source_runtime']
    spec = importlib.util.spec_from_file_location('saved_task_reference_runtime', root/runtime['entry'])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return BoundSources(directory, config, module)


def verified_runtime(directory, config):
    """Check every shipped dependency immediately before loading saved code."""
    runtime = config.get('web_source_runtime', {})
    required = {1:FILES, 2:RESULT_FILES}.get(runtime.get('schema_version',1))
    if (runtime.get('directory') != 'reference-runtime' or runtime.get('entry') != 'unified-job-runtime.py'
            or required is None or not isinstance(runtime.get('sha256'), dict) or set(runtime['sha256']) != required):
        raise ValueError('Bound task reference runtime is incomplete')
    root = directory/'reference-runtime'
    if root.is_symlink() or not root.resolve().is_relative_to(directory):
        raise ValueError('Bound task reference runtime leaves its task')
    for name, expected in runtime['sha256'].items():
        path = root/name
        if path.is_symlink() or not path.is_file():
            raise ValueError('Bound task reference runtime file is missing: '+name)
        with path.open('rb') as stream:
            actual = hashlib.file_digest(stream, 'sha256').hexdigest()
        if actual != expected:
            raise ValueError('Bound task reference runtime checksum changed: '+name)
    return root


class BoundSources:
    def __init__(self, directory, config, module):
        self.directory, self.config, self.module = directory, config, module
        self.digest = module.SOURCES.PREPARED.ArtifactHasher()

    def extension(self, filename):
        if filename not in self.config['web_source_runtime']['sha256']:
            raise ValueError('Task lacks its saved result/example runtime contract')
        path = verified_runtime(self.directory, self.config)/filename
        spec = importlib.util.spec_from_file_location('task_bound_'+path.stem.replace('-','_'),path)
        result = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(result)
        return result

    def sources(self, design):
        return self.module.load(self.directory, self.config, design=design, digest=self.digest)['sources']

    def annotations(self, design):
        return self.module.annotation_sources(self.directory, self.config, design, digest=self.digest)

    def stage_example(self, design):
        self.module.load(self.directory, self.config, design=design, digest=self.digest, require_staged=False)
        return self.module.stage_example(self.directory, self.config, digest=self.digest)

    def stage_upload(self, design):
        verified_runtime(self.directory, self.config)
        stage = getattr(self.module, 'stage_upload', None)
        if not callable(stage):
            raise ValueError('Saved task runtime lacks source-only uploaded-reference staging')
        return stage(self.directory, self.config, design=design, digest=self.digest)

    def stage_quick_demo(self, design):
        self.sources(design)
        return self.extension('unified-example-results.py').stage(self.directory,self.config,design,digest=self.digest)

    def finish(self, directory, native, design, output=None):
        """Publish annotations/distribution from the saved task contract."""
        from .result_annotations import save_annotations
        from .result_distributions import save_distribution
        if 'samples' in design:
            if self.config['web_source_runtime'].get('schema_version',1) >= 2:
                from . import result_annotations, result_distributions
                self.extension('unified-result-runtime.py').publish(
                    directory,self.config,design,native,
                    self.sources(design),self.annotations(design),
                    result_annotations,result_distributions)
            else:
                save_annotations(directory, design, sources=self.annotations(design), native=native)
                save_distribution(directory, design, native)
        without_samples = {key: value for key, value in design.items() if key != 'samples'}
        from .literature_results import finish as native_finish
        return native_finish(directory,native,without_samples,output=output)

    def convert(self, design, *, native=None, output=None, finalize=True):
        """Bind saved settings per invocation without changing shared module globals."""
        from .literature_results import convert
        source_design = self.config.get('web_design', design)
        self.sources(source_design)
        def selected(pid):
            if pid != self.config['web_design']['pipeline_id']:
                raise ValueError('Result conversion requested another task workflow')
            return self.config
        scope = dict(convert.__globals__, settings=selected, finish=self.finish)
        site = scope.get('convert_site')
        if site is not None:
            scope['convert_site'] = FunctionType(site.__code__, dict(site.__globals__, settings=selected, finish=self.finish),
                site.__name__, site.__defaults__, site.__closure__)
        invocation = FunctionType(convert.__code__, scope,
                                  convert.__name__, convert.__defaults__, convert.__closure__)
        return invocation(self.directory, design, native=native, output=output,
                          finalize=finalize)
