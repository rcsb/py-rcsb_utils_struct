##
# File:    EcodClassificationProviderTests.py
# Date:    23-Jun-2021  JDW
#
# Updates:
#  26-Oct-2026 dwp Add test for ECOD source entry IDs (fails once ECOD uses extended PDB IDs)
#  18-Dec-2026  bv Add test that family names and lineages do not depend on the order of rows in the domain file,
#                  and check the 4HHB family name against the source data
#
##
"""
Test cases for operations that read ECOD classification data from flat files -
"""

import logging
import os
import random
import shutil
import tempfile
import time
import unittest

from importlib.metadata import version as get_package_version
from rcsb.utils.struct.EcodClassificationProvider import EcodClassificationProvider

__version__ = get_package_version("rcsb.utils.struct")

HERE = os.path.abspath(os.path.dirname(__file__))
TOPDIR = os.path.dirname(os.path.dirname(HERE))

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s]-%(module)s.%(funcName)s: %(message)s")
logger = logging.getLogger()


# Header and columns of the ECOD domain file format (v295)
DOMAIN_FILE_HEADER = (
    "# ECOD Domain List\n"
    "# Version: vTEST\n"
    "# Generated: 2026-12-18 00:00:00\n"
    "# Ligand cutoff: 4.0 A (NO_LIGANDS_4A = scanned, no contact within cutoff; empty = not scanned)\n"
    "#\n"
)
DOMAIN_FILE_COLUMNS = [
    "uid", "ecod_domain_id", "manual_rep", "f_id", "pdb", "chain", "pdb_range", "seqid_range", "architecture_name", "x_name", "h_name",
    "t_name", "f_name", "assembly_id", "domain_id_short", "range_count", "arch_manual", "x_manual", "h_manual", "t_manual", "f_manual",
    "valid_structure", "ligand_scanned", "ligand_ids", "ligand_residues",
]
# (domain id, pdb, chain, range, architecture, X, H, T, F) - families interleaved, as in the v295 file
DOMAIN_ROWS = [
    ("e1aaaA1", "1aaa", "A", "A:1-140", "alpha arrays", "Globin-like", "Globin-like", "Globin-like", "Globin"),
    ("e1bbbA1", "1bbb", "A", "A:1-150", "alpha arrays", "Globin-like", "Globin-like", "Globin-like", "Bcl-2"),
    ("e1cccB1", "1ccc", "B", "B:2-141", "alpha arrays", "Globin-like", "Globin-like", "Globin-like", "Globin"),
    ("e1dddA1", "1ddd", "A", "A:5-99", "beta barrels", "cradle loop barrel", "RIFT-related", "acid protease", "RVP"),
    ("e1eeeC1", "1eee", "C", "C:1-148", "alpha arrays", "Globin-like", "Globin-like", "Globin-like", "Bcl-2"),
    ("e1fffA1", "1fff", "A", "A:3-100", "beta barrels", "cradle loop barrel", "RIFT-related", "acid protease", "RVP"),
    ("e1fffA2", "1fff", "A", "A:101-240", "alpha arrays", "Globin-like", "Globin-like", "Globin-like", "Globin"),
    # the same X, H, T and F names under two architectures are two different groups
    ("e1gggA1", "1ggg", "A", "A:1-80", "alpha arrays", "Shared X", "Shared H", "Shared T", "Shared F"),
    ("e1hhhA1", "1hhh", "A", "A:1-80", "beta barrels", "Shared X", "Shared H", "Shared T", "Shared F"),
    ("e1iiiB1", "1iii", "B", "B:1-80", "alpha arrays", "Shared X", "Shared H", "Shared T", "Shared F"),
]


def writeDomainFile(filePath, rowL):
    """Write a small ECOD domain file in the v295 format"""
    with open(filePath, "w", encoding="utf-8") as ofh:
        ofh.write(DOMAIN_FILE_HEADER)
        ofh.write("\t".join(DOMAIN_FILE_COLUMNS) + "\n")
        for ii, (domId, pdbId, chainId, pdbRange, aName, xName, hName, tName, fName) in enumerate(rowL):
            rD = {k: "" for k in DOMAIN_FILE_COLUMNS}
            rD.update({"uid": str(ii), "ecod_domain_id": domId, "manual_rep": "False", "f_id": "1.1.1.%d" % ii, "pdb": pdbId, "chain": chainId})
            rD.update({"pdb_range": pdbRange, "seqid_range": pdbRange, "architecture_name": aName, "x_name": xName, "h_name": hName})
            rD.update({"t_name": tName, "f_name": fName, "range_count": "1", "valid_structure": "True"})
            ofh.write("\t".join(rD[k] for k in DOMAIN_FILE_COLUMNS) + "\n")


def getNonShortEntryIds(entryIds):
    """Return the entry IDs that aren't short (4-character) PDB IDs, e.g. extended (12-character) PDB IDs."""
    return sorted({eId for eId in entryIds if len(eId) != 4})


class EcodClassificationProviderTests(unittest.TestCase):
    def setUp(self):
        self.__cachePath = os.path.join(HERE, "test-output", "CACHE")
        #
        self.__startTime = time.time()
        logger.debug("Running tests on version %s", __version__)
        logger.debug("Starting %s at %s", self.id(), time.strftime("%Y %m %d %H:%M:%S", time.localtime()))

    def tearDown(self):
        endTime = time.time()
        logger.debug("Completed %s at %s (%.4f seconds)", self.id(), time.strftime("%Y %m %d %H:%M:%S", time.localtime()), endTime - self.__startTime)

    def testAGetEcodData(self):
        """Test ECOD data access methods"""
        try:
            ecodP = EcodClassificationProvider(cachePath=self.__cachePath, useCache=False)

            pdbIdL = [("4iqn", "C"), ("4gtl", "A"), ("4bt2", "A"), ("4hrt", "A"), ("1pca", "A"), ("1kn6", "A"), ("1jqg", "A")]
            #
            ver = ecodP.getVersion()
            self.assertTrue(ver is not None)
            logger.info("ECOD version %r", ver)
            #
            # family names must match the source data whatever the order of its rows
            self.assertEqual(ecodP.getFamilyNames("4hhb", "A"), ["F: Globin"])
            #
            # e4b2tQ1	AUTO_NONREP	2487.1.1.35	4b2t	Q	Q:219-248,Q:276-369	Q:219-248,Q:276-36
            for pdbTup in pdbIdL:
                fIds = ecodP.getFamilyIds(pdbTup[0], pdbTup[1])
                for fId in fIds:
                    nm = ecodP.getName(fId)
                    self.assertTrue(nm)
                    nmT = ecodP.getNameType(fId)
                    self.assertEqual(nmT, "Family")
                    logger.info("pdbTup %r %r fId: %r name: %r type: %r", pdbTup[0], pdbTup[1], fId, nmT, nm)
                    #
                    lL = ecodP.getIdLineage(fId)
                    self.assertTrue(lL)
                    nL = ecodP.getNameLineage(fId)
                    self.assertTrue(nL)
                    logger.info("pdbTup %r %r lineage ids   %r", pdbTup[0], pdbTup[1], lL)
                    logger.info("pdbTup %r %r lineage names %r", pdbTup[0], pdbTup[1], nL)
                fns = ecodP.getFamilyNames(pdbTup[0], pdbTup[1])
                fRanges = ecodP.getFamilyResidueRanges(pdbTup[0], pdbTup[1])
                logger.info("pdbTup %r %r - %r %r %r", pdbTup[0], pdbTup[1], fIds, fns, fRanges)
        except Exception as e:
            logger.exception("Failing with %s", str(e))
            self.fail()

    def testFamilyNamesIndependentOfRowOrder(self):
        """Family names and lineages do not depend on the order of rows in the ECOD domain file (offline)"""
        expectD = {}
        for domId, pdbId, chainId, _, aName, xName, hName, tName, fName in DOMAIN_ROWS:
            expectD.setdefault((pdbId, chainId), {})[domId] = (fName, ["A: " + aName, "X: " + xName, "H: " + hName, "T: " + tName, "F: " + fName])
        rowOrderL = [DOMAIN_ROWS, list(reversed(DOMAIN_ROWS))]
        for seed in range(5):
            rowL = list(DOMAIN_ROWS)
            random.Random(seed).shuffle(rowL)
            rowOrderL.append(rowL)
        #
        workPath = tempfile.mkdtemp()
        try:
            for ii, rowL in enumerate(rowOrderL):
                srcPath = os.path.join(workPath, "ecod-domains-order-%d.txt" % ii)
                writeDomainFile(srcPath, rowL)
                ecodP = EcodClassificationProvider(cachePath=os.path.join(workPath, "CACHE-%d" % ii), useCache=False, ecodTargetUrl=srcPath, ecodUrlBackupPath=srcPath)
                self.assertEqual(ecodP.getVersion(), "vTEST")
                for (pdbId, chainId), domD in expectD.items():
                    self.assertEqual(sorted(ecodP.getFamilyNames(pdbId, chainId)), sorted("F: " + fName for fName, _ in domD.values()), "%s %s" % (pdbId, chainId))
                    for domId, familyId, _, _, _ in ecodP.getFamilyResidueRanges(pdbId, chainId):
                        fName, nameLineageL = domD[domId]
                        self.assertEqual(ecodP.getName(familyId), "F: " + fName, "%s order %d" % (domId, ii))
                        self.assertEqual(ecodP.getNameType(familyId), "Family")
                        self.assertEqual(ecodP.getNameLineage(familyId), nameLineageL, "%s order %d" % (domId, ii))
        finally:
            shutil.rmtree(workPath, ignore_errors=True)

    def testEcodTreeMethods(self):
        """Test ECOD tree methods --"""
        try:
            ccu = EcodClassificationProvider(cachePath=self.__cachePath, useCache=True)
            nL = ccu.getTreeNodeList()
            logger.info("ECOD node list length %d", len(nL))
            self.assertGreaterEqual(len(nL), 20000)
            logger.info("ECOD nodes %r", nL[:60])
        except Exception as e:
            logger.exception("Failing with %s", str(e))
            self.fail()

    def testEcodSourceEntryIds(self):
        """Check that the ECOD source data still uses short (4-character) PDB IDs.

        Reads the cache built from the source data by testAGetEcodData (which runs first), to avoid downloading the
        large ECOD domain file twice.
        """
        ecodP = EcodClassificationProvider(cachePath=self.__cachePath, useCache=True)
        self.assertTrue(ecodP.testCache())
        # Fails once the source data uses extended PDB IDs; then update this package and rcsb.utils.dictionary for them
        badL = getNonShortEntryIds({pdbId for pdbId, _ in ecodP._EcodClassificationProvider__pdbD})  # pylint: disable=protected-access
        self.assertEqual(badL, [], "ECOD source data has entry IDs that aren't 4-char PDB IDs: %r" % badL[:10])


def ecodProviderSuite():
    suiteSelect = unittest.TestSuite()
    suiteSelect.addTest(EcodClassificationProviderTests("testAGetEcodData"))
    suiteSelect.addTest(EcodClassificationProviderTests("testFamilyNamesIndependentOfRowOrder"))
    suiteSelect.addTest(EcodClassificationProviderTests("testEcodTreeMethods"))
    suiteSelect.addTest(EcodClassificationProviderTests("testEcodSourceEntryIds"))
    return suiteSelect


if __name__ == "__main__":
    mySuite = ecodProviderSuite()
    unittest.TextTestRunner(verbosity=2).run(mySuite)
