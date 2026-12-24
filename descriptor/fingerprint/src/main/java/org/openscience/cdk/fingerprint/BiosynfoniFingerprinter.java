/*
 * Copyright (c) 2026 Marlon Raffelt <git@marlon.raffelt.email>
 *               2026 Manuel Schauer <manuel.schauer@studmail.w-hs.de>
 *               2026 Jonas Schaub <jonas.schaub@uni-jena.de>
 *
 *
 * Contact: cdk-devel@lists.sourceforge.net
 *
 * This program is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; either version 2.1 of the License, or (at
 * your option) any later version. All we ask is that proper credit is given
 * for our work, which includes - but is not limited to - adding the above
 * copyright notice to the beginning of your source code files, and to any
 * copyright notice that you may distribute with programs based on this work.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public
 * License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA.
 */
package org.openscience.cdk.fingerprint;

import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.graph.GraphUtil;
import org.openscience.cdk.graph.invariant.Canon;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IElement;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.util.AbstractMap;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collections;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/**
 * Implementation of the Biosynfoni molecular fingerprint (Nollen, LM., Meijer, D., Sorokina, M. et al. Biosynfoni: a
 * biosynthesis-informed and interpretable lightweight molecular fingerprint. J Cheminform 17, 136 (2025),
 * <a href="https://doi.org/10.1186/s13321-025-01081-6">doi:10.1186/s13321-025-01081-6</a>), a lightweight,
 * biosynthesis-informed, and interpretable fingerprint specifically designed
 * for natural products and natural product-inspired molecules.
 * Look at the <a href="https://github.com/lucinamay/biosynfoni">
 * original Python implementation</a> for more context.
 * <p>
 * The fingerprint consists of 39 predefined substructure keys describing
 * biosynthetically relevant structural motifs, each corresponding to one
 * fingerprint position. The keys are defined by SMARTS patterns; in the refined
 * fingerprint (see below), the 8 carbocycle keys are matched by ring perception
 * instead.
 * </p>
 *
 * <p>
 * Two fingerprint types are supported:
 * </p>
 * <ul>
 *   <li><b>Bit fingerprint</b>: a bit is set if at least one match for the
 *       corresponding SMARTS pattern exists.</li>
 *   <li><b>Count fingerprint</b>: stores the number of accepted matches for
 *       each key. This is the default fingerprint representation described in the reference
 *       publication. As in the reference implementation, all 39 keys are stored in the order of the fingerprint
 *       positions, also those without a match (count 0).</li>
 * </ul>
 *
 *
 * <p>
 * Optionally, overlap filtering can be applied, as in the reference
 * implementation:
 * </p>
 * <ul>
 *   <li><b>Intra-pattern filtering</b>: prevents multiple matches of the same
 *       SMARTS pattern from reusing atoms.</li>
 *   <li><b>Inter-pattern filtering</b>: prevents matches of later SMARTS
 *       patterns from reusing atoms already assigned to earlier patterns.</li>
 * </ul>
 *
 * <p>
 * The given molecule is not modified. The SMARTS patterns are matched against a copy without explicit hydrogen atoms
 * (converted to implicit hydrogen counts), after ring perception and aromaticity detection. This is necessary because
 * several patterns use the SMARTS primitives D (number of explicit connections) and h (number of implicit hydrogen
 * atoms), which were written for heavy-atom graphs as the reference implementation receives them from RDKit; with
 * explicit hydrogen atoms, e.g. a methyl group would not be matched. Hydrogen isotopes (deuterium, tritium) remain
 * explicit atoms, as in the reference implementation, so that e.g. a CD3 group is not matched as methyl group and an
 * OD group is matched as ether oxygen. The implicit hydrogen counts of all atoms except pseudo atoms have to be set,
 * otherwise a CDKException is thrown.
 * </p>
 *
 * <p><b>Original and refined fingerprint:</b> several SMARTS patterns of the reference implementation (version
 * {@code full_1103}) match more or fewer substructures than the definitions of their keys (name and explanation in the
 * reference implementation) describe, and some patterns leave room for chemical interpretation. Therefore, two
 * pattern sets are available, which are chosen for the whole fingerprinter at once via the constructor parameter
 * {@code isOriginalFingerprint} (see {@link #isOriginalFingerprint()}):
 * </p>
 * <ul>
 *   <li><b>Refined fingerprint</b> (default, {@code isOriginalFingerprint = false}): the refined patterns follow the
 *   key definitions more closely. They differ from the original ones in 14 SMARTS patterns and in the matching of the
 *   8 ring keys, which are matched by ring perception in the refined fingerprint instead of by SMARTS patterns as in
 *   the original one (see {@link BiosynfoniKey#getRingSize()}); the other 17 keys are identical. The fingerprint
 *   keeps its 39 positions and their order.</li>
 *   <li><b>Original fingerprint</b> ({@code isOriginalFingerprint = true}): the original patterns of the reference
 *   implementation, which reproduce its counts apart from the differences listed below.</li>
 * </ul>
 * <p>Changes of the refined patterns compared with the original ones, described in detail at the respective keys
 * (see {@link BiosynfoniKey}):</p>
 * <ul>
 *   <li>NADH ({@link BiosynfoniKey#CO_NADH}): the 2'-oxygen atom of the adenosine ribose must not be bonded to a
 *   phosphorus atom, so that NADPH is no longer counted as NADH.</li>
 *   <li>Standard amino acids ({@link BiosynfoniKey#ALL_STD_AMINOS}): the glutamine side chain, which is missing in the
 *   original list although the explanation refers to the 20 standard amino acids, is added, N-alkylated and
 *   esterified residues are matched as well, the counts of arginine and of N-alkylated amino acids do not depend on the
 *   tautomeric or charged form, and lysine must not carry a substituent on its side-chain nitrogen atom.</li>
 *   <li>Non-standard amino acids ({@link BiosynfoniKey#NON_STD_AMINOS}): any side chain is accepted instead of only
 *   the standard side chains; residues matched by the refined standard amino acid pattern are excluded.</li>
 *   <li>Open-chain hexose and pentose ({@link BiosynfoniKey#S_OPENPYR_C6O6}, {@link BiosynfoniKey#S_OPENFUR_C5O5}):
 *   the chain bonds must not be ring bonds, so that sugar rings are no longer matched.</li>
 *   <li>Phenyl-C2-N unit ({@link BiosynfoniKey#D_PHENYL_C2N}): the first chain carbon atom must not belong to a
 *   five-membered ring fused to the benzene ring, so that the pyrrole ring of indoles is no longer matched; the
 *   chain bonds may have any bond order.</li>
 *   <li>Phenyl-C3, -C2, and -C1 units ({@link BiosynfoniKey#D_PHENYL_C3}, {@link BiosynfoniKey#D_PHENYL_C2},
 *   {@link BiosynfoniKey#D_PHENYL_C1}): the ring has to be aromatic; for phenyl-C3 and -C2, the side chain carbon atoms
 *   must not be part of any six-membered ring, instead of only not having a six-membered smallest ring.</li>
 *   <li>Methylmalonyl unit ({@link BiosynfoniKey#D2_METHYLMALONYL}): the methyl group has to be attached to a
 *   branching carbon atom that is no carbonyl carbon atom.</li>
 *   <li>Phosphate and sulfonate ({@link BiosynfoniKey#PHOSPHATE}, {@link BiosynfoniKey#SULFONATE}): one match per
 *   phosphorus or sulfur atom bonded to oxygen instead of one per phosphorus-oxygen or sulfur-oxygen bond.</li>
 *   <li>Ether oxygen ({@link BiosynfoniKey#O_ETHER}): peroxide oxygen atoms are excluded.</li>
 *   <li>Hydroxyl group ({@link BiosynfoniKey#O_HYDROXYL}): hemiacetal hydroxyl groups are matched, and the oxygen
 *   atoms of nitro groups and N-oxides are excluded independently of their notation.</li>
 *   <li>Carbocycles of 3 to 10 atoms (see {@link BiosynfoniKey#getRingSize()}): rings from ring perception instead of
 *   cyclic SMARTS paths, so that the perimeters of fused and bridged ring systems, e.g. a ten-membered ring in
 *   naphthalene, are no longer counted.</li>
 * </ul>
 * <p>The aromatic phenyl rings, the branching point of the methylmalonyl unit, and the N-alkylated and esterified
 * standard amino acids are chemical interpretations; the other changes follow the key definitions. Deliberately broad
 * patterns of the reference implementation, e.g. for isoprene, acetyl, and ethyl units, are kept, as is the definition
 * of the sugar rings by their number of oxygen atoms and the terminal nitrogen pattern
 * ({@link BiosynfoniKey#N_NITRATE}). The same pattern sets are available in
 * the Biosynfoni fragmenter of <a href="https://github.com/FelixBaensch/MORTAR">MORTAR</a>, where the refined patterns
 * are called pattern variants.</p>
 *
 *   <p><b>Known differences to the reference implementation</b>, independent of the pattern set:</p>
 *   <ul>
 *   <li>
 *      Fingerprints generated using intra-substructure overlap filtering can differ from the
 *      <a href="https://github.com/lucinamay/biosynfoni">original Python implementation</a>. The reference
 *      implementation sorts the matches of a SMARTS pattern by their length before selecting non-overlapping
 *      matches. Since all matches of one SMARTS pattern have the same length, this sorting has no effect, and the
 *      matches are accepted greedily in the order in which RDKit finds them, i.e. along the input atom order, so
 *      that its counts can depend on the atom order of the input molecule. This
 *      implementation processes the matches in a canonical atom order instead (a depth-first traversal along the
 *      bonds based on the canonical labels of {@link Canon}), so that the fingerprint does not depend on the input
 *      atom order. If several selections of non-overlapping matches are possible, the selected one can therefore
 *      differ from the one of the reference implementation. The inter-substructure overlap filter does not need a
 *      canonical atom order and gives the same results as the reference implementation (apart from the match limit
 *      described below), because it blocks the atoms of all accepted matches of the previous SMARTS patterns and
 *      checks each match of the current SMARTS pattern independently of the other ones.
 *   </li>
 *   <li>
 *       The reference implementation uses the default limit of 1000 matches per SMARTS pattern of RDKit's
 *       {@code GetSubstructMatches}, so that further matches of a key are ignored there, e.g. it counts 1000 instead
 *       of 1499 ethyl units in an unbranched chain of 1500 carbon atoms. This implementation considers all matches;
 *       the difference only concerns very large molecules.
 *   </li>
 *   <li>
 *       Unlike the list of the reference Python implementation, count fingerprints are returned as an
 *       {@link IntArrayCountFingerprint}. It contains all 39 keys, also those with a count of zero: the hash of a key
 *       is its fingerprint position, and {@link ICountFingerprint#size()} and
 *       {@link ICountFingerprint#numOfPopulatedbins()} are 39, as for the count fingerprint of the
 *       {@link SubstructureFingerprinter}. Consequently, {@link ICountFingerprint#hasHash(int)} is true for every key;
 *       whether a key is matched is given by a count greater than zero ({@link ICountFingerprint#getCountForHash(int)})
 *       or by the bit fingerprint. This way, the fingerprint can be used with
 *       {@link org.openscience.cdk.similarity.Tanimoto}, whose count version is the counted Tanimoto similarity of the
 *       reference publication; keys with a count of zero do not contribute to it.
 *   </li>
 *   <li>
 *       Matching can always differ because the toolkits use different aromaticity models, e.g. five-membered rings
 *       with a positively charged sulfur atom with three neighbours (S-alkylthiophenium ions) are aromatic in RDKit,
 *       but not in the CDK, whereas thiopyrylium rings are aromatic in both. RDKit also converts nitro groups and
 *       N-oxides into their charge-separated form when reading a molecule, so that the original hydroxyl pattern
 *       matches their negatively charged oxygen atom there, but in the CDK only if the molecule is given in this
 *       form (see {@link BiosynfoniKey#O_HYDROXYL}).
 *   </li>
 * </ul>
 *
 * @author Marlon Raffelt (MaRa1778)
 * @author Manuel Schauer (ManuelSchauer)
 * @author Jonas Schaub (JonasSchaub)
 */
public class BiosynfoniFingerprinter extends AbstractFingerprinter {

    /**
     * Biosynfoni substructure keys in the order of the fingerprint positions, i.e. the fingerprint position of a key
     * is its {@link #ordinal()}.
     * <p>
     * The keys and their order correspond to the substructure set {@code full_1103}, the default version of the
     * <a href="https://github.com/lucinamay/biosynfoni">original Python implementation</a> (biosynfoni 1.0.0). The
     * order is relevant for the inter-substructure overlap filter, because the matches of earlier keys block their
     * atoms for all later keys.
     * </p>
     * <p>
     * Each key holds its original SMARTS pattern of the reference implementation ({@link #getOriginalSmarts()}) and
     * its refined SMARTS pattern ({@link #getRefinedSmarts()}), which is identical to the original one for 17 keys.
     * The ring keys are matched by ring perception instead of their SMARTS pattern in the refined fingerprint, see
     * {@link #getRingSize()}. The documentation of each key describes its refinement. Which patterns are used is
     * set for the whole fingerprinter, see {@link BiosynfoniFingerprinter#isOriginalFingerprint()}.
     * </p>
     */
    public enum BiosynfoniKey {
        //Cofactors
        /**
         * Coenzyme A (CoA).
         * <p>
         * SMARTS matches the CoA backbone including the pantetheine chain,
         * diphosphate linker and adenosine moiety, also in acyl-CoA thioesters.
         * </p>
         */
        CO_COA("co_coa", "SCCN~C(~O)CCN~C(~O)C(C(C)(C)COP(O)(~O)OP(~O)(O)OCC1C(C(C(O1)[#7]2~[#6]~[#7]~[#6]~3~[#6](~[#7]~[#6]~[#7]~[#6]~3~2)~[#7])O)OP(~O)(O)O)~O"),
        /**
         * Nicotinamide adenine dinucleotide (NADH).
         * <p>
         * SMARTS matches the complete reduced NADH cofactor, also the oxidised form NAD<sup>+</sup>.
         * </p>
         * <p>
         * Refined pattern: the 2'-oxygen atom of the adenosine ribose must not be bonded to a phosphorus atom
         * ({@code [O;!$(*P)]}). The original pattern also matches NADPH, so that NADPH counts as NADH as well, and with
         * the inter-substructure overlap filter, the following NADPH key can never match.
         * </p>
         */
        CO_NADH("co_nadh",
                "[#6]~1~[#6]~[#6]~[#7](~[#6]~[#6]~1~[#6](~O)~[#7])~[#6]~2~[#6](~[#6](~[#6](~O~2)~[#6]~O~P(~O)(~O)~O~P(~O)(~O)~O~[#6]~[#6]~3~[#6](~[#6](~[#6](~O~3)~[#7]~4~[#6]~[#7]~[#6]~5~[#6](~[#7]~[#6]~[#7]~[#6]~5~4)~[#7])~O)~O)~O)~O",
                "[#6]~1~[#6]~[#6]~[#7](~[#6]~[#6]~1~[#6](~O)~[#7])~[#6]~2~[#6](~[#6](~[#6](~O~2)~[#6]~O~P(~O)(~O)~O~P(~O)(~O)~O~[#6]~[#6]~3~[#6](~[#6](~[#6](~O~3)~[#7]~4~[#6]~[#7]~[#6]~5~[#6](~[#7]~[#6]~[#7]~[#6]~5~4)~[#7])~[O;!$(*P)])~O)~O)~O"),
        /**
         * Nicotinamide adenine dinucleotide phosphate (NADPH).
         * <p>
         * SMARTS matches the complete reduced NADPH cofactor, also the oxidised form NADP<sup>+</sup>.
         * </p>
         */
        CO_NADPH("co_nadph", "[#6]~1~[#6]~[#6]~[#7](~[#6]~[#6]~1~[#6](~O)~[#7])~[#6]~2~[#6](~[#6](~[#6](~O~2)~[#6]~O~P(~O)(~O)~O~P(~O)(~O)~O~[#6]~[#6]~3~[#6](~[#6](~[#6](~O~3)~[#7]~4~[#6]~[#7]~[#6]~5~[#6](~[#7]~[#6]~[#7]~[#6]~5~4)~[#7])~O~P(~O)(~O)~O)~O)~O)~O"),
        //Amino acids
        /**
         * Standard proteinogenic amino acids (free or peptide-bound).
         * <p>
         * SMARTS matches the common amino acid backbone of glycine, of proline, or of an amino acid with one of the
         * standard side chains (pattern taken from the Daylight SMARTS examples).
         * The pattern matches only the amino atom. The side-chain list of the Daylight SMARTS examples, and therefore
         * the original pattern, lacks the glutamine side chain, so that the original patterns match glutamine with
         * neither amino acid key.
         * </p>
         * <p>
         * Refined pattern: residues with a standard side chain whose amino nitrogen atom carries a further carbon
         * substituent, e.g. N-methylated residues in peptides, or whose carboxy group is esterified, e.g. in
         * depsipeptides, are matched as well, since N-methylation and esterification are modifications of standard
         * amino acids. The original pattern does not match them. In addition, the glutamine side chain is added, so
         * that all 20 standard amino acids are matched, as stated in the explanation of the reference implementation
         * ("all standard amino acids, according to definition on daylight.com's A.A. Template for 20 standard
         * a.a.s").
         * </p>
         * <p>
         * The refined pattern also matches arginine independently of the position of the double bond and of the positive
         * charge in the guanidine group, e.g. {@code NC(=N)NCCCC(N)C(=O)O} and {@code NC(N)=NCCCC(N)C(=O)O}, whereas
         * the original pattern requires the double bond to a terminal nitrogen atom. N-alkylated amino acids are matched
         * with a neutral and with a protonated amino nitrogen atom, e.g. N-methylalanine and its zwitterion. The
         * side-chain nitrogen atom of lysine must not carry a substituent: the original pattern accepts any, so that it
         * also matches lysine residues with a modified side chain, e.g. N6-acetyllysine, and pipecolic acid, whose ring
         * is matched as a lysine side chain.
         * </p>
         */
        ALL_STD_AMINOS("allstnd_aminos",
                "[$([$([NX3H,NX4H2+]),$([NX3](C)(C)(C))]1[CX4H]([CH2][CH2][CH2]1)[CX3](=[OX1])[OX2H,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H2][CX3](=[OX1])[OX2H,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H]([$([CH3X4]),$([CH2X4][CH2X4][CH2X4][NHX3][CH0X3](=[NH2X3+,NHX2+0])[NH2X3]),$([CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][SX2H,SX1H0-]),$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][#6X3]1:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]1),$([CHX4]([CH3X4])[CH2X4][CH3X4]),$([CH2X4][CHX4]([CH3X4])[CH3X4]),$([CH2X4][CH2X4][CH2X4][CH2X4][NX4+,NX3+0]),$([CH2X4][CH2X4][SX2][CH3X4]),$([CH2X4][cX3]1[cX3H][cX3H][cX3H][cX3H][cX3H]1),$([CH2X4][OX2H]),$([CHX4]([CH3X4])[OX2H]),$([CH2X4][cX3]1[cX3H][nX3H][cX3]2[cX3H][cX3H][cX3H][cX3H][cX3]12),$([CH2X4][cX3]1[cX3H][cX3H][cX3]([OHX2,OH0X1-])[cX3H][cX3H]1),$([CHX4]([CH3X4])[CH3X4])])[CX3](=[OX1])[OX2H,OX1-,N])]",
                "[$([$([NX3H,NX4H2+]),$([NX3](C)(C)(C)),$([NX4H+](C)(C)(C))]1[CX4H]([CH2][CH2][CH2]1)[CX3](=[OX1])[OX2,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C)),$([NX3](C)(C)(C)),$([NX4H2+](C)(C)),$([NX4H+](C)(C)(C))][CX4H2][CX3](=[OX1])[OX2,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C)),$([NX3](C)(C)(C)),$([NX4H2+](C)(C)),$([NX4H+](C)(C)(C))][CX4H]([$([CH3X4]),$([CH2X4][CH2X4][CH2X4][NHX3][CH0X3](=[NH2X3+,NHX2+0])[NH2X3]),$([CH2X4][CH2X4][CH2X4][NX2+0,NHX3+]=[CH0X3]([NH2X3])[NH2X3]),$([CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][SX2H,SX1H0-]),$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][#6X3]1:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]1),$([CHX4]([CH3X4])[CH2X4][CH3X4]),$([CH2X4][CHX4]([CH3X4])[CH3X4]),$([CH2X4][CH2X4][CH2X4][CH2X4][NH3X4+,NH2X3+0]),$([CH2X4][CH2X4][SX2][CH3X4]),$([CH2X4][cX3]1[cX3H][cX3H][cX3H][cX3H][cX3H]1),$([CH2X4][OX2H]),$([CHX4]([CH3X4])[OX2H]),$([CH2X4][cX3]1[cX3H][nX3H][cX3]2[cX3H][cX3H][cX3H][cX3H][cX3]12),$([CH2X4][cX3]1[cX3H][cX3H][cX3]([OHX2,OH0X1-])[cX3H][cX3H]1),$([CHX4]([CH3X4])[CH3X4])])[CX3](=[OX1])[OX2,OX1-,N])]"),
        /**
         * Non-standard amino acids, i.e. alpha-amino acids that are not matched by {@link #ALL_STD_AMINOS}.
         * <p>
         * The pattern matches only the amino atom.
         * </p>
         * <p>
         * Refined pattern: the first part describes a generic alpha-amino acid, including alpha,alpha-disubstituted
         * ones like 2-aminoisobutyric acid, as stated in the explanation of the reference implementation ("generic
         * amino acid but not a standard amino acid"). The first part of the original pattern lists the standard side
         * chains of {@link #ALL_STD_AMINOS}, so that only amino acids with a standard side chain but a modified amino
         * or carboxy group are matched, e.g. alanine methyl ester, and no amino acid with a non-standard side chain,
         * e.g. ornithine. Since the refined pattern excludes the residues matched by the refined pattern of
         * {@link #ALL_STD_AMINOS}, glutamine is not counted as non-standard, while residues with a modified side
         * chain, e.g. O-glycosylated serine, S-substituted cysteine, cystine, gamma-linked glutamate, or
         * N6-acetyllysine, and pipecolic acid are.
         * </p>
         */
        NON_STD_AMINOS("nonstnd_aminos",
                "[$([NX3,NX4+][CX4H]([$([CH3X4]),$([CH2X4][CH2X4][CH2X4][NHX3][CH0X3](=[NH2X3+,NHX2+0])[NH2X3]),$([CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][SX2H,SX1H0-]),$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][#6X3]1:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]1),$([CHX4]([CH3X4])[CH2X4][CH3X4]),$([CH2X4][CHX4]([CH3X4])[CH3X4]),$([CH2X4][CH2X4][CH2X4][CH2X4][NX4+,NX3+0]),$([CH2X4][CH2X4][SX2][CH3X4]),$([CH2X4][cX3]1[cX3H][cX3H][cX3H][cX3H][cX3H]1),$([CH2X4][OX2H]),$([CHX4]([CH3X4])[OX2H]),$([CH2X4][cX3]1[cX3H][nX3H][cX3]2[cX3H][cX3H][cX3H][cX3H][cX3]12),$([CH2X4][cX3]1[cX3H][cX3H][cX3]([OHX2,OH0X1-])[cX3H][cX3H]1),$([CHX4]([CH3X4])[CH3X4])])[CX3](=[OX1])[O,N]);!$([$([$([NX3H,NX4H2+]),$([NX3](C)(C)(C))]1[CX4H]([CH2][CH2][CH2]1)[CX3](=[OX1])[OX2H,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H2][CX3](=[OX1])[OX2H,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C))][CX4H]([$([CH3X4]),$([CH2X4][CH2X4][CH2X4][NHX3][CH0X3](=[NH2X3+,NHX2+0])[NH2X3]),$([CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][SX2H,SX1H0-]),$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][#6X3]1:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]1),$([CHX4]([CH3X4])[CH2X4][CH3X4]),$([CH2X4][CHX4]([CH3X4])[CH3X4]),$([CH2X4][CH2X4][CH2X4][CH2X4][NX4+,NX3+0]),$([CH2X4][CH2X4][SX2][CH3X4]),$([CH2X4][cX3]1[cX3H][cX3H][cX3H][cX3H][cX3H]1),$([CH2X4][OX2H]),$([CHX4]([CH3X4])[OX2H]),$([CH2X4][cX3]1[cX3H][nX3H][cX3]2[cX3H][cX3H][cX3H][cX3H][cX3]12),$([CH2X4][cX3]1[cX3H][cX3H][cX3]([OHX2,OH0X1-])[cX3H][cX3H]1),$([CHX4]([CH3X4])[CH3X4])])[CX3](=[OX1])[OX2H,OX1-,N])])]",
                "[$([NX3,NX4+][CX4;H1,H0]([*])[CX3](=[OX1])[O,N]);!$([$([$([NX3H,NX4H2+]),$([NX3](C)(C)(C)),$([NX4H+](C)(C)(C))]1[CX4H]([CH2][CH2][CH2]1)[CX3](=[OX1])[OX2,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C)),$([NX3](C)(C)(C)),$([NX4H2+](C)(C)),$([NX4H+](C)(C)(C))][CX4H2][CX3](=[OX1])[OX2,OX1-,N]),$([$([NX3H2,NX4H3+]),$([NX3H](C)(C)),$([NX3](C)(C)(C)),$([NX4H2+](C)(C)),$([NX4H+](C)(C)(C))][CX4H]([$([CH3X4]),$([CH2X4][CH2X4][CH2X4][NHX3][CH0X3](=[NH2X3+,NHX2+0])[NH2X3]),$([CH2X4][CH2X4][CH2X4][NX2+0,NHX3+]=[CH0X3]([NH2X3])[NH2X3]),$([CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][SX2H,SX1H0-]),$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][CH2X4][CX3](=[OX1])[NX3H2]),$([CH2X4][#6X3]1:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]:[$([#7X3H+,#7X2H0+0]:[#6X3H]:[#7X3H]),$([#7X3H])]:[#6X3H]1),$([CHX4]([CH3X4])[CH2X4][CH3X4]),$([CH2X4][CHX4]([CH3X4])[CH3X4]),$([CH2X4][CH2X4][CH2X4][CH2X4][NH3X4+,NH2X3+0]),$([CH2X4][CH2X4][SX2][CH3X4]),$([CH2X4][cX3]1[cX3H][cX3H][cX3H][cX3H][cX3H]1),$([CH2X4][OX2H]),$([CHX4]([CH3X4])[OX2H]),$([CH2X4][cX3]1[cX3H][nX3H][cX3]2[cX3H][cX3H][cX3H][cX3H][cX3]12),$([CH2X4][cX3]1[cX3H][cX3H][cX3]([OHX2,OH0X1-])[cX3H][cX3H]1),$([CHX4]([CH3X4])[CH3X4])])[CX3](=[OX1])[OX2,OX1-,N])])]"),
        //Sugar derivatives
        /**
         * Open-chain hexose.
         * <p>
         * SMARTS matches a linear six-carbon sugar containing an oxygen atom
         * on every carbon atom.
         * </p>
         * <p>
         * Refined pattern: the carbon-carbon bonds must not be ring bonds ({@code !@}), as the name requires. The
         * original pattern also matches cyclic hexoses, e.g. glucopyranose, so that with the inter-substructure
         * overlap filter, hexopyranoses are counted as open-chain hexoses and the following pyranose key cannot match
         * them.
         * </p>
         */
        S_OPENPYR_C6O6("s_openpyr_C6O6",
                "C(~[#8])~C(~[#8])~C(~[#8])~C(~[#8])~C(~[#8])~C(~[#8])",
                "C(~[#8])!@C(~[#8])!@C(~[#8])!@C(~[#8])!@C(~[#8])!@C(~[#8])"),
        /**
         * Open-chain pentose.
         * <p>
         * SMARTS matches a linear five-carbon sugar containing an oxygen atom on every carbon atom.
         * </p>
         * <p>
         * Refined pattern: the carbon-carbon bonds must not be ring bonds ({@code !@}), as the name and the
         * explanation of the reference implementation ("linear furanose, in open form") require. The original
         * pattern also matches furanoses and hexopyranoses.
         * </p>
         */
        S_OPENFUR_C5O5("s_openfur_C5O5",
                "C(~[#8])~C(~[#8])~C(~[#8])~C(~[#8])~C(~[#8])",
                "C(~[#8])!@C(~[#8])!@C(~[#8])!@C(~[#8])!@C(~[#8])"),
        /**
         * Pyranose sugar.
         * <p>
         * SMARTS matches a six-membered sugar ring containing one oxygen atom, with oxygen atoms at three
         * neighbouring ring carbon atoms.
         * </p>
         */
        S_PYRANOSE_C5O4("s_pyranose_C5O4", "C~1~[#8]~C~C(~[#8])~C(~[#8])~C(~[#8])~1"),
        /**
         * Furanose sugar.
         * <p>
         * SMARTS matches a five-membered sugar ring containing one oxygen atom, with oxygen atoms at two
         * neighbouring ring carbon atoms.
         * </p>
         */
        S_FURANOSE_C4O3("s_furanose_C4O3", "C~1~[#8]~C~C(~[#8])~C(~[#8])~1"),
        //alkaloids
        /**
         * Indole ring system.
         * <p>
         * SMARTS matches an indole scaffold with a two-carbon side chain terminating
         * in a nitrogen atom.
         * </p>
         */
        D_INDOLE("d_indoleC2N_12", "c1cccc2c1c(~[#6]~[#6]~[#7])cn2"),
        /**
         * Phenethylamine motif.
         * <p>
         * SMARTS matches a benzene ring connected to a two-carbon chain
         * ending in a nitrogen atom.
         * </p>
         * <p>
         * Refined pattern: the benzene ring atom that carries the chain must not be part of a five-membered ring, i.e.
         * the first chain carbon atom must not belong to a five-membered ring fused to the benzene ring, and the chain
         * is written with any-bond expressions. In the original pattern, the chain is written without bond symbols,
         * i.e. with single or aromatic bonds, and may form a five-membered ring with the benzene ring, so that the
         * pyrrole ring of every indole is matched as phenethylamine unit, as well as, e.g., 2-aminoindane. The refined
         * condition also excludes chains that leave such a ring after the first carbon atom, e.g. the side chain of
         * gramine or of indan-1-ylmethanamine. Like the ring condition of the phenyl patterns (see
         * {@link #D_PHENYL_C3}), the condition refers to the benzene ring, but only to five-membered rings, so that
         * isoquinolines, whose phenethylamine unit forms a six-membered ring with the benzene ring, are still matched,
         * as are chains in five-membered rings that are not fused to the benzene ring, e.g. in 3-phenylpyrrolidine.
         * </p>
         */
        D_PHENYL_C2N("d_phenylC2N_9",
                "c1ccccc1[#6][#6][#7]",
                "c1cccc[c;!$(*~1~*~*~*~*~1)]1[#6]~[#6]~[#7]"),
        /**
         * Six-membered nitrogen-containing ring.
         * <p>
         * SMARTS matches a six-membered ring consisting of five carbon atoms and one
         * nitrogen atom, regardless of aromaticity.
         * </p>
         */
        D_C5N("d_c5n_6", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#7]~1"),
        /**
         * Five-membered nitrogen-containing ring.
         * <p>
         * SMARTS matches a five-membered ring consisting of four carbon atoms and one
         * nitrogen atom, regardless of aromaticity.
         * </p>
         */
        D_C4N("d_c4n_5", "[#6]~1~[#6]~[#6]~[#6]~[#7]~1"),
        //Phenyls from Shikimate pathway
        /**
         * Phenylpropyl motif, i.e. a C6-C3 unit from the shikimate pathway.
         * <p>
         * SMARTS matches a phenyl ring attached to a three-carbon side chain. The ring atoms must not be part of
         * further rings ({@code R1}), and the second and third side chain carbon atoms must not be part of a
         * six-membered ring.
         * </p>
         * <p>
         * Refined pattern: the ring has to be aromatic, so that cyclohexyl groups and monocyclic terpenes, e.g.
         * menthane derivatives, are not matched; non-aromatic shikimate derivatives like shikimic acid are therefore
         * not matched either. The side chain carbon atoms must not be part of any six-membered ring, which is written
         * as the recursive SMARTS {@code $(*~1~*~*~*~*~*~1)} with any-bond expressions, so that rings with a
         * non-aromatic double bond, e.g. cyclohexene, are recognised as well; without bond symbols, as in
         * {@code $(*1*****1)}, a bond means single or aromatic in SMARTS. The original pattern excludes these atoms
         * via {@code [#6;!$([r6])]} only if their smallest ring is six-membered, so that, e.g., carbon atoms in a
         * six-membered ring fused to the five-membered lactone ring of aryltetralin lignans are not excluded. See the
         * <a href="https://github.com/cdk/cdk/issues/1292">GitHub issue</a> for the meaning of the r primitive.
         * </p>
         */
        D_PHENYL_C3("d_phenylC3_9_strict",
                "[#6;R1]~1~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~1~[#6]~[#6;!$([r6])]~[#6;!$([r6])]",
                "[c;R1]1[c;R1][c;R1][c;R1][c;R1][c;R1]1~[#6]~[#6;!$(*~1~*~*~*~*~*~1)]~[#6;!$(*~1~*~*~*~*~*~1)]"),
        /**
         * Phenethyl motif, i.e. a C6-C2 unit.
         * <p>
         * SMARTS matches a phenyl ring attached to a two-carbon side chain. The second side chain carbon atom must not
         * be part of a six-membered ring. The refined pattern is described at {@link #D_PHENYL_C3}.
         * </p>
         */
        D_PHENYL_C2("d_phenylC2_8_strict",
                "[#6;R1]~1~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~1~[#6]~[#6;!$([r6])]",
                "[c;R1]1[c;R1][c;R1][c;R1][c;R1][c;R1]1~[#6]~[#6;!$(*~1~*~*~*~*~*~1)]"),
        /**
         * Benzyl motif, i.e. a C6-C1 unit.
         * <p>
         * SMARTS matches a phenyl ring attached to a single carbon atom. Refined pattern: the ring has to be aromatic,
         * see {@link #D_PHENYL_C3}.
         * </p>
         */
        D_PHENYL_C1("d_phenylC1_7_strict",
                "[#6;R1]~1~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~[#6;R1]~1~[#6]",
                "[c;R1]1[c;R1][c;R1][c;R1][c;R1][c;R1]1~[#6]"),
        //Carbon chains
        /**
         * Isoprene unit.
         * <p> SMARTS matches a branched five-carbon motif corresponding to an isoprene
         * building block. Since atomic numbers are used, both aromatic and
         * aliphatic carbon atoms may be matched. According to the explanation of the reference implementation, the
         * pattern deliberately ignores double bonds to detect isoprene units within fused rings.</p>
         */
        D_ISOPRENE("d_isoprene_5", "[#6]~[#6](~[#6])~[#6]~[#6]"),
        /**
         * Acetyl group.
         * <p> SMARTS matches a two-carbon chain connected to an oxygen atom. Since
         * atomic numbers are used, both aromatic and aliphatic carbon atoms
         * may be matched.</p>
         */
        D2_ACETYL("d2_acetyl_C2O1", "[#6]~[#6]~[#8]"),
        /**
         * Methylmalonyl motif.
         * <p> SMARTS matches a three-carbon motif terminating in a methyl carbon
         * (degree 1, three implicit hydrogens), corresponding to the
         * methylmalonyl building block.</p>
         * <p>
         * Refined pattern: the methyl group must be attached to an aliphatic carbon atom with at least three
         * heavy-atom neighbours that is not a carbonyl carbon atom, i.e. to a branching point as in polyketide chains
         * built from methylmalonyl units; terpenoid methyl groups are still matched, but with the inter-substructure
         * overlap filter, they are taken by the isoprene key first. The original pattern matches every
         * C-C-CH<sub>3</sub> motif, including chain ends, methyl groups on aromatic rings, and methyl ketones, i.e.
         * typically acetate-derived structures.
         * </p>
         */
        D2_METHYLMALONYL("d2_methylmalonyl_C3",
                "[#6]~[#6][C;D1;h3]",
                "[#6]~[C;D3,D4;!$(*=[#8])]-[C;D1;h3]"),
        /**
         * Ethyl group.
         * <p> SMARTS matches two connected carbon atoms, regardless of the bond order. Since atomic
         * numbers are used, both aromatic and aliphatic carbon atoms may be
         * matched.</p>
         */
        D_ETHYL("d_ethyl_2", "[#6]~[#6]"),
        /**
         * Methyl group.
         * <p> SMARTS matches a terminal methyl carbon (degree 1) carrying three
         * implicit hydrogen atoms.</p>
         */
        D_METHYL("d_methyl_1", "[C;D1;h3]"),
        //Phosphorus- and sulfur-containing functional groups
        /**
         * Phosphate group.
         * <p> SMARTS matches a phosphorus atom connected to an oxygen atom by any bond.
         * </p>
         * <p>
         * Refined pattern: only the phosphorus atom is matched, so that every phosphorus atom bonded to at least one
         * oxygen atom is counted once. The original pattern {@code P~O} matches every phosphorus-oxygen pair, so that
         * one phosphate group is counted four times, although the explanation of the reference implementation states
         * that additional oxygen atoms are not matched.
         * </p>
         */
        PHOSPHATE("phosphate_2", "P~O", "[P;$(*~[#8])]"),
        /**
         * Sulfonate group.
         * <p> SMARTS matches a sulfur atom connected to an oxygen atom by any bond, e.g. in sulfoxides, sulfones,
         * sulfonates, and sulfates.
         * </p>
         * <p>
         * Refined pattern: only the sulfur atom is matched, so that every sulfur atom bonded to at least one oxygen
         * atom is counted once. The original pattern {@code S~O} matches every sulfur-oxygen pair, e.g. four times
         * for one sulfate group.
         * </p>
         */
        SULFONATE("sulfonate_2", "S~O", "[S;$(*~[#8])]"),
        //halide
        /**
         * Fluorine atom.
         * <p> SMARTS matches any fluorine atom.
         * </p>
         */
        HAL_F("hal_f", "[#9]"),
        /**
         * Chlorine atom.
         * <p> SMARTS matches any chlorine atom.
         * </p>
         */
        HAL_CL("hal_cl", "[#17]"),
        /**
         * Bromine atom.
         * <p> SMARTS matches any bromine atom.
         * </p>
         */
        HAL_BR("hal_br", "[#35]"),
        /**
         * Iodine atom.
         * <p> SMARTS matches any iodine atom.
         * </p>
         */
        HAL_I("hal_i", "[#53]"),
        //functional groups
        /**
         * Terminal nitrogen atom.
         * <p> SMARTS matches any aliphatic nitrogen atom with exactly one bonded neighbor
         * (SMARTS degree = 1). This pattern is not restricted to nitrate groups despite
         * the constant name.</p>
         * <p>
         * The pattern also matches nitriles and imines, although the explanation of the reference implementation
         * states "N with one single bond". It is kept in the refined fingerprint, because a restriction to single
         * bonds would make the count depend on the notation of tautomeric groups, e.g. two terminal nitrogen atoms
         * with a single bond in the guanidine group of arginine written as {@code NC(N)=NCCC[C@H](N)C(=O)O}, but
         * only one in {@code NC(=N)NCCC[C@H](N)C(=O)O}.
         * </p>
         */
        N_NITRATE("n_nitrate_1", "[N;D1]"),
        /**
         * Epoxide group.
         * <p> SMARTS matches an oxygen atom that is part of a three-membered ring.
         * The x2 constraint ensures that the oxygen has exactly two ring bonds,
         * restricting the match to oxygen atoms incorporated into the ring rather than exocyclic oxygen atoms.
         * </p>
         */
        O_EPOXY("o_epoxy_1", "[O;x2;r3]"),
        /**
         * Ether group.
         * <p>
         * SMARTS matches a non-cyclic ether oxygen connecting two atoms while
         * excluding esters, phosphates and sulfates.
         * </p>
         * <p>
         * Refined pattern: oxygen atoms bonded to a further oxygen atom, i.e. acyclic peroxides, are excluded as well.
         * </p>
         */
        O_ETHER("o_ether_1",
                "[O;D2;!h;!$(*C=O);X2;!R;!$(*P);!$(*S)]",
                "[O;D2;!h;!$(*C=O);X2;!R;!$(*P);!$(*S);!$(*[#8])]"),
        /**
         * Hydroxyl group.
         * <p>
         * SMARTS matches a hydroxyl (-OH) group or a deprotonated hydroxyl group (-O<sup>-</sup>) attached to a carbon
         * or nitrogen atom while excluding carboxylic acids.
         * </p>
         * <p>
         * The original pattern excludes oxygen atoms bonded to a carbon atom that carries a further oxygen atom
         * ({@code !$(*C~O)}), which also excludes the hydroxyl groups of hemiacetals and hemiketals, e.g. the anomeric
         * hydroxyl group of reducing sugars; its parts {@code !$(P)} and {@code !$(S)} have no effect because they test
         * the oxygen atom itself.
         * </p>
         * <p>
         * Refined pattern: only oxygen atoms bonded to a carbonyl carbon atom are excluded ({@code !$(*C=O)}).
         * Additionally, oxygen atoms bonded to a nitrogen atom that carries a further oxygen atom
         * ({@code !$(*[#7]~[#8])}), i.e. the oxygen atoms of nitro groups and nitrate esters, and negatively charged
         * oxygen atoms bonded to a positively charged nitrogen atom ({@code !$([#8-][#7+])}), i.e. the oxygen atoms of
         * N-oxides, are excluded. These groups can be written in a pentavalent form ({@code N(=O)=O}, {@code N=O}), in
         * which the oxygen atom is not matched because it is doubly bonded, or in a charge-separated form
         * ({@code [N+](=O)[O-]}, {@code [N+][O-]}), in which the singly bonded {@code [O-]} would otherwise be matched
         * as deprotonated hydroxyl group, so that the result depended on the representation of the same molecule. In
         * neither form, these oxygen atoms are (deprotonated) hydroxyl groups: the negative charge is a formal charge
         * and does not result from the removal of a proton. The reference implementation matches this {@code [O-]}
         * because RDKit converts nitro groups and N-oxides into the charge-separated form when reading a molecule.
         * Hydroxylamines, oximes, and hydroxamic acids, whose uncharged nitrogen atom carries only one oxygen atom,
         * are still matched.
         * </p>
         */
        O_HYDROXYL("o_hydroxyl_1",
                "[#8;D1;h,!v2;$(*[#6,#7]);!$(*C~O);!$(P);!$(S)]",
                "[#8;D1;h,!v2;$(*[#6,#7]);!$(*C=O);!$(*[#7]~[#8]);!$([#8-][#7+])]"),
        //rings
        /**
         * Three-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C3("r_c3", "[#6]~1~[#6]~[#6]~1", 3),
        /**
         * Four-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C4("r_c4", "[#6]~1~[#6]~[#6]~[#6]~1", 4),
        /**
         * Five-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C5("r_c5", "[#6]~1~[#6]~[#6]~[#6]~[#6]~1", 5),
        /**
         * Six-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C6("r_c6", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1", 6),
        /**
         * Seven-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C7("r_c7", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~1", 7),
        /**
         * Eight-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C8("r_c8", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~1", 8),
        /**
         * Nine-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C9("r_c9", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~1", 9),
        /**
         * Ten-membered carbon ring, regardless of aromaticity. Matched by ring perception in the refined
         * fingerprint, see {@link #getRingSize()}.
         */
        R_C10("r_c10", "[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~1", 10);

        /**
         * Readable name of the fingerprint feature, as used in the reference implementation.
         */
        private final String label;

        /**
         * Original SMARTS pattern of the reference implementation.
         */
        private final String originalSmarts;

        /**
         * Refined SMARTS pattern, identical to the original one if the key has no refinement.
         */
        private final String refinedSmarts;

        /**
         * Number of ring atoms of a ring key, 0 for all other keys.
         */
        private final int ringSize;

        /**
         * Creates a key whose refined SMARTS pattern is identical to the original one.
         *
         * @param label  descriptive name of the fingerprint feature
         * @param smarts SMARTS pattern used to identify the structural motif
         */
        BiosynfoniKey(String label, String smarts) {
            this(label, smarts, smarts, 0);
        }

        /**
         * Creates a key with a refined SMARTS pattern.
         *
         * @param label          descriptive name of the fingerprint feature
         * @param originalSmarts original SMARTS pattern of the reference implementation
         * @param refinedSmarts  refined SMARTS pattern
         */
        BiosynfoniKey(String label, String originalSmarts, String refinedSmarts) {
            this(label, originalSmarts, refinedSmarts, 0);
        }

        /**
         * Creates a ring key, which is matched by its SMARTS pattern in the original fingerprint and by ring
         * perception in the refined fingerprint (see {@link #getRingSize()}).
         *
         * @param label    descriptive name of the fingerprint feature
         * @param smarts   SMARTS pattern of the ring
         * @param ringSize number of ring atoms
         */
        BiosynfoniKey(String label, String smarts, int ringSize) {
            this(label, smarts, smarts, ringSize);
        }

        /**
         * Creates a Biosynfoni fingerprint key definition.
         *
         * <p>Each key consists of a readable label and the SMARTS patterns
         * describing a biosynthetically relevant structural motif. During
         * fingerprint generation, the SMARTS pattern is matched against the
         * molecule to determine the presence or frequency of the corresponding
         * feature.</p>
         *
         * @param label          descriptive name of the fingerprint feature
         * @param originalSmarts original SMARTS pattern of the reference implementation
         * @param refinedSmarts  refined SMARTS pattern
         * @param ringSize       number of ring atoms of a ring key, 0 for all other keys
         */
        BiosynfoniKey(String label, String originalSmarts, String refinedSmarts, int ringSize) {
            this.label = label;
            this.originalSmarts = originalSmarts;
            this.refinedSmarts = refinedSmarts;
            this.ringSize = ringSize;
        }

        /**
         * Returns the readable label of this fingerprint feature, as used in the reference implementation.
         *
         * @return the feature label
         */
        public String getLabel() {
            return this.label;
        }

        /**
         * Returns the original SMARTS pattern of this key, as used in the reference implementation (version
         * {@code full_1103}). It is used if {@link BiosynfoniFingerprinter#isOriginalFingerprint()} is {@code true}.
         *
         * @return the original SMARTS pattern
         */
        public String getOriginalSmarts() {
            return this.originalSmarts;
        }

        /**
         * Returns the refined SMARTS pattern of this key, which is identical to the original one if the key has no
         * refinement. It is used if {@link BiosynfoniFingerprinter#isOriginalFingerprint()} is {@code false} (default),
         * except for the ring keys, which are matched by ring perception then (see {@link #getRingSize()}).
         *
         * @return the refined SMARTS pattern
         */
        public String getRefinedSmarts() {
            return this.refinedSmarts;
        }

        /**
         * Returns the number of ring atoms of a ring key, or 0 for all other keys.
         * <p>
         * A ring SMARTS pattern like {@code [#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1} matches every closed path of the given
         * size, also along the perimeter of fused or bridged ring systems, e.g. the ten carbon atoms of the perimeter
         * of naphthalene, decalin, or steroids, or the six carbon atoms of the perimeter of bicyclo[3.1.0]hexane. In
         * the refined fingerprint, ring keys are therefore matched by ring perception instead of their SMARTS
         * pattern: every relevant cycle (see {@link Cycles#relevant(IAtomContainer)}) of the given size that consists
         * only of carbon atoms is a match. The relevant cycles are the union of all minimum cycle bases, so they do
         * not depend on the input atom order, and they include all faces of symmetric ring systems like cubane.
         * </p>
         * <p>
         * Consequently, a carbocycle that is bridged by a heteroatom is not counted if the bridge divides it into
         * smaller rings, e.g. the six-membered carbocycle of 1,4-cineole ({@code CC(C)C12CCC(C)(CC1)O2}), whose relevant
         * cycles are the two five-membered rings with the oxygen atom, or the seven-membered one of tropane
         * ({@code CN1C2CCCC1CC2}), whose relevant cycles are the five- and the six-membered ring with the nitrogen atom.
         * The original patterns match both carbocycles.
         * </p>
         *
         * @return number of ring atoms, 0 if the key is not a ring key
         */
        public int getRingSize() {
            return this.ringSize;
        }
    }

    /**
     * Default of whether the original SMARTS patterns of the reference implementation are used instead of the refined
     * ones, see {@link #isOriginalFingerprint()}: {@code false}, i.e. the refined fingerprint is generated by default.
     */
    public static final boolean IS_ORIGINAL_FINGERPRINT_DEFAULT = false;

    /**
     * Whether the original SMARTS patterns of the reference implementation are used ({@code true}) or the refined
     * ones ({@code false}, default), see {@link #isOriginalFingerprint()}. Applies to all keys at once.
     */
    private final boolean isOriginalFingerprint;

    /**
     * Enables filtering of overlapping matches within the same substructure.
     */
    private final boolean intraSubOverlapToggle;

    /**
     * Enables filtering of overlapping matches between different substructures.
     */
    private final boolean interSubOverlapToggle;

    /**
     * Array holding prepared Patterns, indexed by the key position; null for the ring keys in the refined fingerprint,
     * which are matched by ring perception (see {@link BiosynfoniKey#getRingSize()}).
     */
    private final SmartsPattern[] smartsPatterns;

    /**
     * Number of keys, i.e. of fingerprint positions.
     */
    private static final int FINGERPRINT_SIZE = BiosynfoniKey.values().length;

    /**
     * Orders matches given as ascending sorted canonical atom indices lexicographically.
     * If one match is a prefix of the other, the shorter match is ordered first.
     */
    private static final Comparator<int[]> CANONICAL_MATCH_ORDER = (a, b) -> {
        int length = Math.min(a.length, b.length);
        for (int i = 0; i < length; i++) {
            int comparison = Integer.compare(a[i], b[i]);
            if (comparison != 0) {
                return comparison;
            }
        }
        return Integer.compare(a.length, b.length);
    };

    /**
     * Creates a Biosynfoni fingerprinter using the refined SMARTS patterns (see {@link #isOriginalFingerprint()}) with
     * both intra- and inter-substructure overlap filtering disabled. This
     * constructor provides the default configuration of the fingerprinter.
     */
    public BiosynfoniFingerprinter() {
        this(false, false, BiosynfoniFingerprinter.IS_ORIGINAL_FINGERPRINT_DEFAULT);
    }

    /**
     * Creates a Biosynfoni fingerprinter using the refined SMARTS patterns (see {@link #isOriginalFingerprint()}) with
     * the specified overlap filtering configuration.
     *
     * @param intraSubOverlapToggle whether intra-substructure overlap filtering is enabled
     * @param interSubOverlapToggle whether inter-substructure overlap filtering is enabled
     */
    public BiosynfoniFingerprinter(boolean intraSubOverlapToggle, boolean interSubOverlapToggle) {
        this(intraSubOverlapToggle, interSubOverlapToggle, BiosynfoniFingerprinter.IS_ORIGINAL_FINGERPRINT_DEFAULT);
    }

    /**
     * Creates a Biosynfoni fingerprinter with the specified overlap filtering configuration and pattern set.
     *
     * @param intraSubOverlapToggle whether intra-substructure overlap filtering is enabled
     * @param interSubOverlapToggle whether inter-substructure overlap filtering is enabled
     * @param isOriginalFingerprint whether the original SMARTS patterns of the reference implementation are used
     *                              instead of the refined ones (default {@code false}, see
     *                              {@link #IS_ORIGINAL_FINGERPRINT_DEFAULT} and {@link #isOriginalFingerprint()})
     */
    public BiosynfoniFingerprinter(boolean intraSubOverlapToggle, boolean interSubOverlapToggle,
                                   boolean isOriginalFingerprint) {
        this.interSubOverlapToggle = interSubOverlapToggle;
        this.intraSubOverlapToggle = intraSubOverlapToggle;
        this.isOriginalFingerprint = isOriginalFingerprint;

        this.smartsPatterns = new SmartsPattern[BiosynfoniFingerprinter.FINGERPRINT_SIZE];

        int i = 0;
        for (BiosynfoniKey key : BiosynfoniKey.values()) {
            if (isOriginalFingerprint || key.getRingSize() == 0) {
                //the molecule is prepared once for all patterns in getFilteredMatches(), so the automatic
                // preparation of every pattern (ring perception and aromaticity detection) is disabled
                String smarts = isOriginalFingerprint ? key.getOriginalSmarts() : key.getRefinedSmarts();
                this.smartsPatterns[i] = SmartsPattern.create(smarts).setPrepare(false);
            }
            i++;
        }

    }

    /**
     * Returns whether the original SMARTS patterns of the reference implementation (version {@code full_1103}) are
     * used ({@code true}) or the refined ones ({@code false}, default, see {@link #IS_ORIGINAL_FINGERPRINT_DEFAULT}).
     * The setting applies to all keys at once and can only be set in the constructor
     * {@link #BiosynfoniFingerprinter(boolean, boolean, boolean)}. The refinements are described in the class
     * documentation and at the respective keys (see {@link BiosynfoniKey}). The original fingerprint reproduces the
     * reference implementation, apart from the differences listed in the class documentation; the refined fingerprint
     * keeps the 39 positions and their order.
     *
     * @return true if the original SMARTS patterns are used, false if the refined ones are used
     */
    public boolean isOriginalFingerprint() {
        return this.isOriginalFingerprint;
    }

    /**
     * {@inheritDoc}
     */
    @Override
    public IBitFingerprint getBitFingerprint(IAtomContainer container) throws CDKException {

        if (container == null) {
            throw new NullPointerException("container must not be null");
        }
        BitSet biosynfoniBitSet = new BitSet(BiosynfoniFingerprinter.FINGERPRINT_SIZE);

        if (container.isEmpty()) {
            return new BitSetFingerprint(biosynfoniBitSet);
        }

        List<List<int[]>> filteredMatches = this.getFilteredMatches(container);
        for (int i = 0; i < filteredMatches.size(); i++) {
            if (!filteredMatches.get(i).isEmpty()) {
                biosynfoniBitSet.set(i);
            }

        }
        return new BitSetFingerprint(biosynfoniBitSet);
    }

    /**
     * {@inheritDoc}
     */
    @Override
    public ICountFingerprint getCountFingerprint(IAtomContainer container) throws CDKException {
        if (container == null) {
            throw new NullPointerException("container must not be null");
        }
        return BiosynfoniFingerprinter.createCountFingerprint(container.isEmpty()
                ? Collections.<List<int[]>>emptyList() : this.getFilteredMatches(container));
    }

    /**
     * Creates the count fingerprint from the accepted matches of every key: the hash of a key is its fingerprint
     * position and its count is the number of its accepted matches. All keys are stored, also those without a match
     * (count 0), as in the list of the reference implementation and in the count fingerprint of the
     * {@link SubstructureFingerprinter}. The hashes are in ascending order, as
     * {@link IntArrayCountFingerprint#getCountForHash(int)} (binary search) and the count Tanimoto similarity (merge
     * of the hashes of two fingerprints) require. The size of the fingerprint
     * ({@link ICountFingerprint#size()}) is the number of keys, as for the count fingerprint of the
     * {@link SubstructureFingerprinter}, instead of the 2<sup>32</sup> possible hashes of an
     * {@link IntArrayCountFingerprint}.
     *
     * @param filteredMatches accepted matches per key, in the order of the fingerprint positions; empty for an empty
     *                        molecule
     * @return count fingerprint
     */
    private static ICountFingerprint createCountFingerprint(List<List<int[]>> filteredMatches) {
        IntArrayCountFingerprint fingerprint = new IntArrayCountFingerprint() {
            @Override
            public long size() {
                return BiosynfoniFingerprinter.FINGERPRINT_SIZE;
            }
        };
        fingerprint.hitHashes = new int[BiosynfoniFingerprinter.FINGERPRINT_SIZE];
        fingerprint.numOfHits = new int[BiosynfoniFingerprinter.FINGERPRINT_SIZE];
        for (int position = 0; position < BiosynfoniFingerprinter.FINGERPRINT_SIZE; position++) {
            fingerprint.hitHashes[position] = position;
            fingerprint.numOfHits[position] = position < filteredMatches.size()
                    ? filteredMatches.get(position).size() : 0;
        }
        return fingerprint;
    }

    /**
     * {@inheritDoc}
     *
     * <p>The map contains the labels of all keys (see {@link BiosynfoniKey#getLabel()}) with their counts, including
     * the keys without a match (count 0), also for an empty molecule. It iterates over the keys in the order of the
     * fingerprint positions.</p>
     */
    @Override
    public Map<String, Integer> getRawFingerprint(IAtomContainer container) throws CDKException {

        if (container == null) {
            throw new NullPointerException("container must not be null");
        }
        List<List<int[]>> filteredMatches = container.isEmpty() ? null : this.getFilteredMatches(container);
        Map<String, Integer> rawFingerprint = new LinkedHashMap<>(
                (BiosynfoniFingerprinter.FINGERPRINT_SIZE + 1) * 4 / 3);

        int index = 0;
        for (BiosynfoniKey key : BiosynfoniKey.values()) {
            rawFingerprint.put(key.getLabel(), filteredMatches == null ? 0 : filteredMatches.get(index).size());
            index++;
        }
        return rawFingerprint;
    }

    @Override
    public int getSize() {
        return BiosynfoniFingerprinter.FINGERPRINT_SIZE;
    }

    /**
     * {@inheritDoc}
     *
     * <p>The parameters are the pattern set ({@link #isOriginalFingerprint()}) and the settings of the two overlap
     * filters, so that the version description ({@link #getVersionDescription()}) distinguishes fingerprints that
     * were generated with different configurations.</p>
     */
    @Override
    protected List<Map.Entry<String, String>> getParameters() {
        return Arrays.asList(
                new AbstractMap.SimpleImmutableEntry<>("isOriginalFingerprint",
                        Boolean.toString(this.isOriginalFingerprint)),
                new AbstractMap.SimpleImmutableEntry<>("intraSubOverlapToggle",
                        Boolean.toString(this.intraSubOverlapToggle)),
                new AbstractMap.SimpleImmutableEntry<>("interSubOverlapToggle",
                        Boolean.toString(this.interSubOverlapToggle)));
    }

    /**
     * Checks that the implicit hydrogen count is set for every atom of the given molecule, except for pseudo atoms.
     * Several SMARTS patterns use the primitives h and D, and the canonical atom order of the intra-substructure
     * overlap filter ({@link Canon#label(IAtomContainer, int[][])}) requires the implicit hydrogen counts. Without
     * this check, a molecule without implicit hydrogen counts would be matched as if the counts were 0 without overlap
     * filter, but would cause a {@link NullPointerException} with the intra-substructure overlap filter.
     * <p>
     * The input molecule has to be checked before its explicit hydrogen atoms are suppressed, because an unset count
     * of an atom bonded to a suppressed hydrogen atom is treated as 0 and increased then, so that it is set but wrong
     * afterwards. An unset count of the explicit hydrogen atoms themselves is irrelevant if they are suppressed; the
     * remaining ones are checked in the copy.
     * </p>
     *
     * @param aMolecule               the molecule to check
     * @param areHydrogenAtomsIgnored whether unset counts of explicit hydrogen atoms are accepted
     * @throws CDKException if the implicit hydrogen count of an atom other than a pseudo atom is not set
     */
    private static void checkImplicitHydrogenCounts(IAtomContainer aMolecule, boolean areHydrogenAtomsIgnored)
            throws CDKException {
        for (IAtom atom : aMolecule.atoms()) {
            if (atom.getImplicitHydrogenCount() == null && !(atom instanceof IPseudoAtom)
                    && !(areHydrogenAtomsIgnored && Objects.equals(atom.getAtomicNumber(), IElement.H))) {
                throw new CDKException("The implicit hydrogen count of an atom (" + atom.getSymbol()
                        + ") is not set; it has to be set before the Biosynfoni fingerprint is generated, e.g. by"
                        + " the CDKHydrogenAdder");
            }
        }
    }

    /**
     * Finds and filters the substructure matches for all SMARTS patterns
     * defined for this fingerprint.
     *
     * <p>The patterns are matched against a copy of the molecule in which explicit
     * hydrogen atoms are suppressed (see the class documentation), so that the given
     * molecule is not modified. The copy is prepared once for SMARTS pattern
     * matching (ring perception and aromaticity detection). If the
     * intra-substructure overlap filter is enabled, a canonical atom index
     * mapping is generated to make the filter independent of the input atom
     * order. Each SMARTS pattern is then matched against the copy (the ring keys
     * of the refined fingerprint by ring perception, see {@link BiosynfoniKey#getRingSize()}), and the
     * resulting matches are filtered before being added to the result list. If
     * the inter-substructure overlap filter is enabled, the atoms of the accepted
     * matches are blocked for all following SMARTS patterns.</p>
     *
     * <p>The atom indices of the returned matches refer to the copy. They are identical
     * to the atom indices of the given molecule if it does not contain explicit hydrogen
     * atoms that are suppressed.</p>
     *
     * @param container the molecule to search for SMARTS pattern matches
     * @return a list containing the filtered matches for each SMARTS pattern
     * @throws CDKException if the implicit hydrogen count of an atom is not set, see
     *                      {@link #checkImplicitHydrogenCounts(IAtomContainer, boolean)}, or if there are too many
     *                      relevant cycles, see {@link #getRelevantCarbocyclesBySize(IAtomContainer)}
     */
    private List<List<int[]>> getFilteredMatches(IAtomContainer container) throws CDKException {
        BiosynfoniFingerprinter.checkImplicitHydrogenCounts(container, true);
        IAtomContainer molecule = AtomContainerManipulator.copyAndSuppressedHydrogens(container);
        BiosynfoniFingerprinter.checkImplicitHydrogenCounts(molecule, false);
        //marks ring atoms and bonds (for the ring primitives, e.g. R, r, and @) and applies the Daylight aromaticity
        // model for all patterns; SmartsPattern.prepare() only requests the aromaticity detection
        Cycles.markRingAtomsAndBonds(molecule);
        SmartsPattern.prepare(molecule);
        int[] canonicalIndex = null;
        if (this.intraSubOverlapToggle) {
            canonicalIndex = this.getCanonicalIndexMap(molecule);
        }
        //ring keys are matched by ring perception in the refined fingerprint, see BiosynfoniKey.getRingSize()
        Map<Integer, List<int[]>> carbocyclesBySize = this.isOriginalFingerprint
                ? null : BiosynfoniFingerprinter.getRelevantCarbocyclesBySize(molecule);
        //atoms of the accepted matches of the previous SMARTS patterns, only used by the inter-substructure overlap
        // filter
        boolean[] blockedByPreviousPatterns = new boolean[molecule.getAtomCount()];
        List<List<int[]>> filteredMatches = new ArrayList<>(BiosynfoniFingerprinter.FINGERPRINT_SIZE);
        BiosynfoniKey[] keys = BiosynfoniKey.values();
        for (int i = 0; i < keys.length; i++) {
            List<int[]> uniqueMatches = this.smartsPatterns[i] == null
                    ? carbocyclesBySize.getOrDefault(keys[i].getRingSize(), Collections.emptyList())
                    : Arrays.asList(this.smartsPatterns[i].matchAll(molecule).uniqueAtoms().toArray());
            List<int[]> subMatches = this.getSubMatches(uniqueMatches, canonicalIndex, blockedByPreviousPatterns);
            if (this.interSubOverlapToggle) {
                for (int[] subMatch : subMatches) {
                    for (int atomIndex : subMatch) {
                        blockedByPreviousPatterns[atomIndex] = true;
                    }
                }
            }
            filteredMatches.add(subMatches);
        }
        return filteredMatches;
    }

    /**
     * Applies the configured overlap filters to the unique atom matches of a key.
     *
     * <p>Depending on the configured overlap options, the matches
     * are filtered for overlaps either within the same SMARTS pattern
     * or with matches identified by previously processed SMARTS patterns.</p>
     *
     * @param uniqueMatches             the unique atom matches of the key, i.e. of its SMARTS pattern or, for the ring
     *                                  keys in the refined fingerprint, the relevant carbocycles of its size; not
     *                                  altered
     * @param canonicalIndex            the canonical atom index mapping used for intra-pattern overlap filtering;
     *                                  null if the intra-substructure overlap filter is disabled
     * @param blockedByPreviousPatterns flags of the atoms of the accepted matches of the previously processed SMARTS
     *                                  patterns, indexed by atom index, used for inter-pattern overlap filtering
     * @return a list of filtered atom matches for the given SMARTS pattern
     */
    private List<int[]> getSubMatches(List<int[]> uniqueMatches, int[] canonicalIndex,
                                      boolean[] blockedByPreviousPatterns) {
        List<int[]> subMatches = new ArrayList<>(uniqueMatches);
        if (this.intraSubOverlapToggle) {
            subMatches = this.intraSubOverlap(subMatches, canonicalIndex);
        }
        if (this.interSubOverlapToggle) {
            subMatches = this.interSubOverlap(subMatches, blockedByPreviousPatterns);
        }
        return subMatches;
    }

    /**
     * Filters overlapping matches within a single SMARTS pattern.
     *
     * <p>Matches are first ordered according to their canonical atom indices to eliminate dependence on the input
     * atom order. For this, the atom indices of each match are translated to canonical atom indices and sorted in
     * ascending order. The matches are then sorted lexicographically using {@link #CANONICAL_MATCH_ORDER}, e.g.
     * {@code {0,1}} before {@code {1,2}} before {@code {2,3}}.</p>
     *
     * <p>The reference implementation sorts the matches by their length instead. Since all matches of one
     * SMARTS pattern have the same length, this sorting has no effect there, and the selected matches depend
     * on the order in which the toolkit finds them, i.e. on the input atom order. The same molecule with a
     * different atom order could therefore result in different counts. Sorting by canonical atom indices
     * ensures that the result is identical for every atom order of the molecule.</p>
     *
     * <p>The ordered matches are then processed sequentially. A match is accepted
     * only if none of its atoms have already been assigned to a previously
     * accepted match of the same SMARTS pattern.</p>
     *
     * <p>Accepted matches block all of their atoms from being reused by later
     * matches, resulting in a set of atom-disjoint matches for the SMARTS
     * pattern. The canonical indices are only used to determine the processing
     * order; the returned matches contain the original atom indices, like the
     * matches of the other filters.</p>
     *
     * @param subMatches     the matches of a single SMARTS pattern
     * @param canonicalIndex mapping from the original atom indices to their canonical
     *                       ordering
     * @return the filtered list of non-overlapping matches
     */
    private List<int[]> intraSubOverlap(List<int[]> subMatches, int[] canonicalIndex) {
        List<int[]> filteredSubMatches = new ArrayList<>(subMatches.size());
        List<int[]> canonMatches = new ArrayList<>(subMatches.size());

        for (int[] subMatch : subMatches) {
            int[] canonMatch = new int[subMatch.length];

            for (int i = 0; i < subMatch.length; i++) {
                canonMatch[i] = canonicalIndex[subMatch[i]];
            }

            Arrays.sort(canonMatch);
            canonMatches.add(canonMatch);
        }
        //the positions of the matches are sorted by their canonical indices, so that the original matches are kept
        Integer[] order = new Integer[subMatches.size()];
        for (int i = 0; i < order.length; i++) {
            order[i] = i;
        }
        //the reference implementation processes the matches in the order in which RDKit finds them, i.e. along the
        // input atom order (its sorting by match length does not change the order of matches of the same pattern);
        // here, the canonical atom order is used instead, which also follows the bonds, see getCanonicalIndexMap()
        Arrays.sort(order, (aPosition, bPosition) -> BiosynfoniFingerprinter.CANONICAL_MATCH_ORDER.compare(
                canonMatches.get(aPosition), canonMatches.get(bPosition)));
        boolean[] blockedAtoms = new boolean[canonicalIndex.length];
        for (int position : order) {
            int[] subMatch = subMatches.get(position);
            if (!BiosynfoniFingerprinter.hasOverlap(subMatch, blockedAtoms)) {
                filteredSubMatches.add(subMatch);
                for (int atomIndex : subMatch) {
                    blockedAtoms[atomIndex] = true;
                }
            }
        }

        return filteredSubMatches;
    }


    /**
     * Filters matches to prevent atom reuse across different SMARTS patterns.
     * Retains only the matches of the current SMARTS pattern that do not share any atom with the accepted
     * matches of the previously processed SMARTS patterns. The flags of these atoms are maintained in
     * {@link #getFilteredMatches(IAtomContainer)}, so they do not have to be collected again for every pattern.
     *
     * @param subMatches                the atom-index matches ({@code int[]}) of the current
     *                                  SMARTS pattern
     * @param blockedByPreviousPatterns flags of the atoms of the accepted matches of the previously processed SMARTS
     *                                  patterns, indexed by atom index
     * @return a list of matches that do not overlap with atoms used by
     * previous SMARTS patterns
     */
    private List<int[]> interSubOverlap(List<int[]> subMatches, boolean[] blockedByPreviousPatterns) {
        List<int[]> filteredSubMatches = new ArrayList<>(subMatches.size());
        for (int[] aMatch : subMatches) {
            if (!BiosynfoniFingerprinter.hasOverlap(aMatch, blockedByPreviousPatterns)) {
                filteredSubMatches.add(aMatch);
            }
        }
        return filteredSubMatches;
    }

    /**
     * Returns the relevant cycles of the given molecule that consist only of carbon atoms, grouped by their size, as
     * matches of the ring keys in the refined fingerprint (see {@link BiosynfoniKey#getRingSize()}). Only cycles up to
     * the size of the largest ring key are determined. The number of larger relevant cycles can grow exponentially,
     * e.g. it doubles with every sugar ring of a cyclodextrin, so that determining all of them fails for large
     * macrocycles.
     *
     * @param aMolecule the molecule, prepared for SMARTS pattern matching
     * @return atom indices of the relevant carbocycles by ring size
     * @throws CDKException if there are too many relevant cycles up to the size of the largest ring key
     */
    private static Map<Integer, List<int[]>> getRelevantCarbocyclesBySize(IAtomContainer aMolecule) throws CDKException {
        int largestRingSize = 0;
        for (BiosynfoniKey key : BiosynfoniKey.values()) {
            largestRingSize = Math.max(largestRingSize, key.getRingSize());
        }
        Map<Integer, List<int[]>> carbocyclesBySize = new HashMap<>();
        for (int[] path : Cycles.relevant().find(aMolecule, largestRingSize).paths()) {
            //the path is closed, i.e. its last atom index repeats the first one
            int[] cycle = Arrays.copyOf(path, path.length - 1);
            boolean isCarbocycle = true;
            for (int atomIndex : cycle) {
                if (aMolecule.getAtom(atomIndex).getAtomicNumber() != IElement.C) {
                    isCarbocycle = false;
                    break;
                }
            }
            if (isCarbocycle) {
                carbocyclesBySize.computeIfAbsent(cycle.length, size -> new ArrayList<>()).add(cycle);
            }
        }
        return carbocyclesBySize;
    }

    /**
     * Checks whether a SMARTS match reuses atoms that have already been assigned
     * to previously accepted matches.
     *
     * <p>The method iterates over all atom indices in the supplied match and
     * returns {@code true} as soon as one of them is flagged in
     * {@code blockedAtoms}. Otherwise, {@code false} is returned.</p>
     *
     * @param aMatch       the atom indices of the SMARTS match to check
     * @param blockedAtoms flags of the atoms already assigned to previously
     *                     accepted matches, indexed by atom index
     * @return {@code true} if the match shares at least one atom with
     * {@code blockedAtoms}; otherwise {@code false}
     */
    private static boolean hasOverlap(int[] aMatch, boolean[] blockedAtoms) {
        for (int atomIndex : aMatch) {
            if (blockedAtoms[atomIndex]) {
                return true;
            }
        }
        return false;
    }

    /**
     * Computes a mapping from the original atom indices of a molecule to their
     * canonical indices, i.e. a numbering of the atoms that does not depend on
     * the input atom order.
     *
     * <p>The atoms are numbered in the order of a depth-first traversal along the
     * bonds that starts at the atom with the smallest canonical label of the CDK
     * canonical labelling ({@link Canon#label(IAtomContainer, int[][])}) and visits
     * the neighbours of an atom in the order of their canonical labels. Disconnected
     * components are traversed one after the other, in the order of their smallest
     * canonical label. This follows the same principle as the atom order of the unique
     * SMILES of the molecule, without depending on the SMILES module, and is identical to it for molecules
     * without explicit hydrogen atoms; the Biosynfoni fragmenter of MORTAR uses the same numbering. In contrast to
     * numbering the atoms directly by their canonical labels, neighbouring atoms get
     * close indices, so that the intra-substructure overlap filter selects the matches
     * along chains and rings. Like this, the matches are packed about as densely as by
     * the reference implementation, which processes them along the input atom order,
     * e.g. two instead of one ethyl unit in the chain of four carbon atoms of
     * thiophene 1,1-dioxide. Stereochemistry is not considered, as in
     * the SMARTS patterns. The traversal is iterative to support large molecules.</p>
     *
     * <p>The returned array is indexed by the original atom index: for an atom with
     * original index {@code i}, its canonical index is given by {@code canonicalIndex[i]}.
     * The mapping is independent of the overlap filter settings; it is only used by the
     * intra-substructure overlap filter. The method is package-private for testing.</p>
     *
     * @param aMolecule the molecule for which the canonical atom index mapping is
     *                  computed
     * @return an array mapping original atom indices to canonical atom indices
     */
    int[] getCanonicalIndexMap(IAtomContainer aMolecule) {
        int[][] g = GraphUtil.toAdjList(aMolecule);
        long[] labels = Canon.label(aMolecule, g);

        Integer[] atomsByLabel = new Integer[labels.length];
        for (int i = 0; i < labels.length; i++) {
            atomsByLabel[i] = i;
        }
        Arrays.sort(atomsByLabel, Comparator.comparingLong((Integer i) -> labels[i]));
        //neighbours are pushed in descending label order, so that the one with the smallest label is visited first
        Comparator<Integer> descendingLabel = Comparator.comparingLong((Integer i) -> labels[i]).reversed();

        int[] canonicalIndex = new int[labels.length];
        Arrays.fill(canonicalIndex, -1);
        int nextIndex = 0;
        Deque<Integer> stack = new ArrayDeque<>();
        for (int start : atomsByLabel) {
            if (canonicalIndex[start] >= 0) {
                continue;
            }
            stack.push(start);
            while (!stack.isEmpty()) {
                int atom = stack.pop();
                if (canonicalIndex[atom] >= 0) {
                    continue;
                }
                canonicalIndex[atom] = nextIndex++;
                Integer[] neighbours = new Integer[g[atom].length];
                for (int k = 0; k < neighbours.length; k++) {
                    neighbours[k] = g[atom][k];
                }
                Arrays.sort(neighbours, descendingLabel);
                for (int neighbour : neighbours) {
                    if (canonicalIndex[neighbour] < 0) {
                        stack.push(neighbour);
                    }
                }
            }
        }
        return canonicalIndex;
    }
}
