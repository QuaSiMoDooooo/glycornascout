#!/usr/bin/env python3
# Purpose: Run unmodified HTSeq counting with stable numeric-to-ASCII quality conversion
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import HTSeq
from HTSeq.scripts.count import main

QUALITY_TABLE=bytes.maketrans(bytes(range(256)),bytes((x+33)%256 for x in range(256)))
ORIGINAL_READER=HTSeq.BAM_Reader

class StableQuality:
    """Forward every alignment field, converting numeric PHRED scores deterministically."""
    __slots__=('alignment',)
    def __init__(self,alignment):
        self.alignment=alignment
    def __getattr__(self,name):
        if name=='qual':
            quality=self.alignment.query_qualities
            return None if quality is None else bytes(quality).translate(QUALITY_TABLE).decode('ascii')
        return getattr(self.alignment,name)

class StableQualityReader(ORIGINAL_READER):
    def __iter__(self):
        self.record_no=0
        for alignment in self.sf:
            yield HTSeq.SAM_Alignment.from_pysam_AlignedSegment(StableQuality(alignment),self.sf)
            self.record_no+=1

if __name__=='__main__':
    HTSeq.BAM_Reader=StableQualityReader
    HTSeq.SAM_Reader=StableQualityReader
    main()
