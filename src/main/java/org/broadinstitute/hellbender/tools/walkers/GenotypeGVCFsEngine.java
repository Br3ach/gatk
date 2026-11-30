package org.broadinstitute.hellbender.tools.walkers;


import com.google.common.annotations.VisibleForTesting;
import htsjdk.samtools.util.Locatable;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.cmdline.argumentcollections.DbsnpArgumentCollection;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.utils.dragstr.DragstrParams;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_RMSMappingQuality;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.utils.GenotypeUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;

import java.util.*;
import java.util.stream.Collectors;

/**
 * Engine class to allow for other classes to replicate the behavior of GenotypeGVCFs. See {@link GenotypeGVCFs} for details
 *
 * Usage:
 * -Pass the genotype args into the constructor, which will the initialize the engine completely
 * Get the appropriate writer and write the appropriate header via {@link #setupVCFWriter}
 * Repeatedly call {@link #callRegion} to call variants in each region, and add them to your writer
 */

public class GenotypeGVCFsEngine
{
    private static final Logger logger = LogManager.getLogger(GenotypeGVCFsEngine.class);
    private static final String GVCF_BLOCK = "GVCFBlock";

    //the annotation engine
    private VariantAnnotatorEngine annotationEngine = null;

    //the genotyping engine
    private GenotypingEngine<?> forceOutputGenotypingEngine = null;
    private MinimalGenotypingEngine genotypingEngine = null;

    // the INFO field annotation key names to remove
    private final List<String> infoFieldAnnotationKeyNamesToRemove = new ArrayList<>();

    private GenotypeCalculationArgumentCollection genotypeArgs;

    // INFO Header names that require alt alleles
    final LinkedHashSet<String> infoHeaderAltAllelesLineNames = new LinkedHashSet<>();

    private boolean includeNonVariants;

    private VCFHeader outputHeader;

    private SampleList samples;

    private DragstrParams dragStrParams;

    final VCFHeader inputVCFHeader;

    final boolean   keepSB;

    /**
     * Create and initialize a new GenotypeGVCFsEngine given a collection of GenotypeGVCF arguments and a VCF header
     *  @param annotationEngine variantAnnotatorEngine with annotations to process already added
     * @param genotypeArgs command-line arguments for the GenotypeGVCFs caller
     * @param includeNonVariants true to save INFO header names that require alt alleles
     * @param inputVCFHeader header for the VCF
     * @param keepSB keep SB attribute (STRAND_BIAS_BY_SAMPLE)
     */
    public GenotypeGVCFsEngine(final VariantAnnotatorEngine annotationEngine, final GenotypeCalculationArgumentCollection genotypeArgs,
                               final boolean includeNonVariants, final VCFHeader inputVCFHeader, final boolean keepSB)
    {
        this.annotationEngine = annotationEngine;
        this.genotypeArgs = genotypeArgs;
        this.includeNonVariants = includeNonVariants;
        this.inputVCFHeader = inputVCFHeader;
        this.keepSB = keepSB;
        initialize();
    }

    private void initialize()
    {
        samples = new IndexedSampleList(inputVCFHeader.getGenotypeSamples()); //todo should this be getSampleNamesInOrder?

        // Request INFO field annotations inheriting from RankSumTest and RMSAnnotation added to remove list
        for ( final InfoFieldAnnotation annotation :  annotationEngine.getInfoAnnotations() ) {
            if ( annotation instanceof RankSumTest ||
                    annotation instanceof AS_RMSMappingQuality ||
                    annotation instanceof RMSMappingQuality) {
                final List<String> keyNames = annotation.getKeyNames();
                if ( !keyNames.isEmpty() ) {
                    infoFieldAnnotationKeyNamesToRemove.add(keyNames.get(0));
                }
            }
        }

        // We only want the engine to generate the AS_QUAL key if we are using AlleleSpecific annotations.
        genotypingEngine = new MinimalGenotypingEngine(createMinimalArgs(false), samples,
                annotationEngine.getInfoAnnotations().stream().anyMatch(AnnotationUtils::isAlleleSpecific), this.dragStrParams);
        forceOutputGenotypingEngine = new MinimalGenotypingEngine(createMinimalArgs(true), samples,
                annotationEngine.getInfoAnnotations().stream().anyMatch(AnnotationUtils::isAlleleSpecific), null, genotypingEngine);

        if ( includeNonVariants ) {
            // Save INFO header names that require alt alleles
            for ( final VCFHeaderLine headerLine : inputVCFHeader.getMetaDataInInputOrder() ) {
                if (headerLine instanceof VCFInfoHeaderLine ) {
                    if (((VCFInfoHeaderLine) headerLine).getCountType() == VCFHeaderLineCount.A) {
                        infoHeaderAltAllelesLineNames.add(((VCFInfoHeaderLine) headerLine).getID());
                    }
                }
            }
        }
    }

    public VariantContext callRegion(Locatable loc, List<VariantContext> variants, ReferenceContext ref, FeatureContext features,
                                     ReferenceConfidenceVariantContextMerger merger, boolean somaticInput, double tlodThreshold,
                                     double sqThreshold, double afTolerance, final boolean outputNonVariants) //do work for apply
    {
        return callRegion(loc, variants, ref, features, merger, somaticInput, tlodThreshold, sqThreshold, afTolerance,
                outputNonVariants, true);
    }

    // Hidden deletion parents use the same germline call but have no output annotations to calculate.
    VariantContext callRegion(Locatable loc, List<VariantContext> variants, ReferenceContext ref, FeatureContext features,
                              ReferenceConfidenceVariantContextMerger merger, boolean somaticInput, double tlodThreshold,
                              double sqThreshold, double afTolerance, final boolean outputNonVariants, final boolean annotateOutput)
    {
        final List<VariantContext> variantsToProcess = getVariantSubsetToProcess(loc, variants, outputNonVariants);

        if (dragStrParams == null || genotypeArgs.dontUseDragstrPriors) {
            ref.setWindow(10, 10); //TODO this matches the gatk3 behavior but may be unnecessary
        } else {
            ref.setWindow(dragStrParams.maximumLengthInBasePairs(), dragStrParams.maximumLengthInBasePairs());
        }
        genotypingEngine.setReferenceContext(ref);
        final List<VariantContext> selected = !somaticInput && variantsToProcess.size() > 1 && inputVCFHeader.getNGenotypeSamples() > 1
                ? selectCohortLocusGenotypes(loc, variantsToProcess) : variantsToProcess;
        final List<VariantContext> exactStarts = somaticInput ? Collections.emptyList()
                : selected.stream().filter(record -> record.getStart() == loc.getStart()).limit(2).toList();
        final List<VariantContext> somaticPhaseSources = somaticInput ? selected.stream()
                .filter(vc -> vc.getStart() == loc.getStart()).toList() : List.of();
        final VariantContext mergedVC = merger.merge(selected, loc, ref.getBase(), true, false);
        final VariantContext regenotypedVC = somaticInput ? regenotypeSomaticVC(mergedVC, ref, features, outputNonVariants, tlodThreshold, sqThreshold, afTolerance, somaticPhaseSources) :
                regenotypeVC(mergedVC, ref, features, outputNonVariants, exactStarts.size() == 1 ? exactStarts.get(0) : null,
                        annotateOutput);

        if (somaticInput) {
            return ReferenceConfidenceVariantContextMerger.omitUndeclaredSomaticFallbackAD(regenotypedVC, selected, outputHeader);
        }
        if (regenotypedVC != null) {
            genotypingEngine.recordSampleDeletions(regenotypedVC);
        }
        return regenotypedVC;
    }

    private static final String INDEXED_PHASE_DESCRIPTION = "Allele-indexed physical phase";
    // CombineGVCFs verifies indexed phase against the called genotype before replacing it with a no-call.
    // The declaration applies to phased no-calls at variant records, not reference blocks.
    static final VCFHeaderLine MASKED_INDEXED_PHASE_HEADER = new VCFHeaderLine("GATKIndexedPhaseBeforeMasking", "1");

    static String phaseAttribute(final Genotype genotype, final String key) {
        final Object value = genotype.getExtendedAttribute(key);
        if (value == null) {
            return null;
        }
        final String text = value.toString();
        return text.isBlank() || VCFConstants.MISSING_VALUE_v4.equals(text) ? null : text;
    }

    private static String physicalPhaseDescription(final VCFHeader header) {
        final VCFFormatHeaderLine format = header.getFormatHeaderLine(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
        return format != null && format.getType() == VCFHeaderLineType.String
                && format.isFixedCount() && format.getCount() == 1 ? format.getDescription() : "";
    }

    static boolean hasIndexedPhaseFormat(final VCFHeader header) {
        return INDEXED_PHASE_DESCRIPTION.equals(physicalPhaseDescription(header));
    }

    private static String mapPhysicalPhase(final VariantContext source, final List<Allele> sourceAlleles,
                                           final Genotype before, final VariantContext result,
                                           final List<Allele> outputAlleles, final Genotype after,
                                           final List<Allele> concreteSourceAlts, final boolean hasLegacyFormat,
                                           final boolean hasIndexedFormat, final boolean verifiesMaskedPhase, final String pgt) {
        if (!after.isCalled() || after.isHomRef() || before.getPloidy() != after.getPloidy()
                || (after.getPloidy() == 1 && !hasIndexedFormat)
                || after.getAlleles().contains(Allele.NO_CALL) || after.getAlleles().contains(Allele.NON_REF_ALLELE)
                || before.getAlleles().contains(Allele.NON_REF_ALLELE)) {
            return null;
        }

        final List<Allele> outputCall = after.getAlleles().stream()
                .map(a -> outputAlleles.get(result.getAlleleIndex(a))).collect(Collectors.toList());
        final List<Allele> sourceCall = before.getAlleles().stream()
                .map(a -> a.isNoCall() ? a : sourceAlleles.get(source.getAlleleIndex(a))).collect(Collectors.toList());
        if (!matchesKnownAlleles(outputCall, sourceCall, before.isPhased() && after.isPhased())) {
            return null;
        }

        final boolean verifiedMaskedCall = before.isNoCall() && before.isPhased() && verifiesMaskedPhase
                && !concreteSourceAlts.isEmpty();
        if (verifiedMaskedCall) {
            final String ps = phaseAttribute(before, VCFConstants.PHASE_SET_KEY);
            if (before.getPloidy() != 2 || !after.isPhased()
                    || phaseAttribute(before, GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY) == null
                    || ps == null || !ps.equals(phaseAttribute(after, VCFConstants.PHASE_SET_KEY))) {
                return null;
            }
        }

        // CombineGVCFs can keep phase tags after removing GT and changing the ALT list.
        // With multiple concrete ALTs or a spanning deletion, a no-call cannot establish the tagged allele.
        if (before.isNoCall() && !verifiedMaskedCall && (concreteSourceAlts.size() > 1 || sourceAlleles.contains(Allele.SPAN_DEL)
                || sourceAlleles.contains(GATKVCFConstants.SPANNING_DELETION_SYMBOLIC_ALLELE_DEPRECATED))) {
            return null;
        }

        final boolean legacyTag = !hasIndexedFormat && before.getPloidy() == 2 && isBinaryHetPgt(pgt);
        final List<List<Allele>> legacyCalls = new ArrayList<>(2);
        if (legacyTag) {
            final List<Allele> calledAlts = concreteSourceAlts.stream().filter(sourceCall::contains).collect(Collectors.toList());
            if (calledAlts.isEmpty() && sourceCall.contains(Allele.NO_CALL) && concreteSourceAlts.size() > 1) {
                // A merge can retain the binary legacy tag after losing the sample's original ALT.
                // The regenerated genotype cannot recover that identity.
                return null;
            }
            final List<Allele> possibleAlts = calledAlts.isEmpty() ? concreteSourceAlts : calledAlts;
            if (possibleAlts.size() == 1) {
                final Allele alt = possibleAlts.get(0);
                // HaplotypeCaller can attach group orientation to a homozygous-ALT call. If
                // GT was omitted, only an ALT identified in the source can support that reading.
                final List<Allele> homAlt = List.of(alt, alt);
                if (hasLegacyFormat && matchesKnownAlleles(homAlt, sourceCall, before.isPhased())) {
                    legacyCalls.add(homAlt);
                }
                for (final Allele partner : sourceAlleles) {
                    if (partner.isReference() || partner.equals(Allele.SPAN_DEL)) {
                        final List<Allele> ordered = pgt.equals("1|0") ? List.of(alt, partner) : List.of(partner, alt);
                        if (matchesKnownAlleles(ordered, sourceCall, before.isPhased())) {
                            legacyCalls.add(ordered);
                        }
                    }
                }
            }
        }

        final String legacyOutput = legacyCalls.stream().anyMatch(call -> matchesKnownAlleles(call, outputCall, after.isPhased()))
                ? pgt : null;
        if (legacyTag && hasLegacyFormat) {
            return legacyOutput;
        }

        final List<Allele> indexedPhase = parseIndexedPhase(pgt, sourceAlleles, before.getPloidy());
        if (indexedPhase == null) {
            return null;
        }
        if (indexedPhase.stream().anyMatch(a -> !a.isCalled() || a.equals(Allele.NON_REF_ALLELE))
                || !matchesKnownAlleles(indexedPhase, sourceCall, before.isPhased())) {
            return legacyOutput;
        }
        final String indexedOutput = matchesKnownAlleles(indexedPhase, outputCall, after.isPhased())
                ? indexedPhase.stream().map(a -> String.valueOf(outputAlleles.indexOf(a))).collect(Collectors.joining("|")) : null;

        // The writer retains the input PGT declaration. Under the legacy declaration a binary
        // heterozygous tag refers to a site-specific ALT, so ALT 1 must carry that same meaning.
        if (hasLegacyFormat && isBinaryHetPgt(indexedOutput) && !isConcreteAlt(outputAlleles.get(1))) {
            return null;
        }

        // Without an encoding declaration, require both source-supported readings to agree.
        return legacyCalls.isEmpty() || Objects.equals(legacyOutput, indexedOutput) ? indexedOutput : null;
    }

    static List<Allele> parseIndexedPhase(final String pgt, final List<Allele> alleles, final int ploidy) {
        final String[] tokens = pgt.split("\\|", -1);
        if (tokens.length != ploidy) {
            return null;
        }
        final List<Allele> phase = new ArrayList<>(tokens.length);
        try {
            for (final String token : tokens) {
                phase.add(alleles.get(Integer.parseInt(token)));
            }
        } catch (final NumberFormatException | IndexOutOfBoundsException e) {
            return null;
        }
        return phase;
    }

    private static boolean isBinaryHetPgt(final String pgt) {
        return "0|1".equals(pgt) || "1|0".equals(pgt);
    }

    private static boolean isConcreteAlt(final Allele allele) {
        return allele.isNonReference() && !allele.isSymbolic() && !allele.equals(Allele.SPAN_DEL);
    }

    static boolean matchesKnownAlleles(final List<Allele> mapped, final List<Allele> call, final boolean phased) {
        if (phased) {
            for (int i = 0; i < call.size(); i++) {
                if (call.get(i).isCalled() && !call.get(i).equals(mapped.get(i))) {
                    return false;
                }
            }
            return true;
        }
        return call.stream().filter(Allele::isCalled).allMatch(a ->
                Collections.frequency(call, a) <= Collections.frequency(mapped, a));
    }

    /**
     * Re-genotype (and re-annotate) a combined genomic VC
     * @return a new VariantContext or null if the site turned monomorphic and we don't want such sites
     */
    private VariantContext regenotypeVC(final VariantContext originalVC, final ReferenceContext ref, final FeatureContext features,
                                       final boolean includeNonVariants, final VariantContext phaseSource, final boolean annotateOutput) {
        Utils.nonNull(originalVC);

        final VariantContext result;
        boolean preserveForcedCalls = false;
        boolean preserveReferenceGq = false;

        // only re-genotype polymorphic sites
        if ( originalVC.isVariant()  && originalVC.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0 ) {
            // note that the calculateGenotypes method also calculates the QUAL score
            final GenotypingEngine.GVCFGenotypingResult genotyped =
                    (includeNonVariants ? forceOutputGenotypingEngine : genotypingEngine).calculateGVCFGenotypes(originalVC, phaseSource);
            final VariantContext regenotypedVC = genotyped.call();
            if (regenotypedVC == null) {
                return null;
            }
            if (GATKVariantContextUtils.isProperlyPolymorphic(regenotypedVC) || includeNonVariants) {
                // Note that reversetrimAlleles must be performed after the annotations are finalized because the reducible annotation data maps
                // were generated and keyed on the un reverseTrimmed alleles from the starting VariantContexts. Thus reversing the order will make
                // it difficult to recover the data mapping due to the keyed alleles no longer being present in the variant context.
                preserveForcedCalls = genotyped.preserveForcedCalls();
                preserveReferenceGq = preserveForcedCalls && genotyped.prunedGenotypeEvidence();
                final VariantContext phased = restorePhase(regenotypedVC, phaseSource, originalVC.getReference());
                final VariantContext withGenotypingAnnotations =
                        addGenotypingAnnotations(originalVC, phased, genotyped.prunedDiploidLikelihoods(),
                                genotyped.prunedGenotypeEvidence());
                final VariantContext withAnnotations = annotateOutput
                        ? annotationEngine.finalizeAnnotations(withGenotypingAnnotations, originalVC) : withGenotypingAnnotations;
                final int[] relevantIndices = regenotypedVC.getAlleles().stream().mapToInt(a -> originalVC.getAlleles().indexOf(a)).toArray();
                final VariantContext trimmed = GATKVariantContextUtils.reverseTrimAlleles(withAnnotations);
                final GenotypesContext updatedGTs = subsetAlleleSpecificFormatFields(outputHeader, trimmed.getGenotypes(), relevantIndices);
                result = new VariantContextBuilder(trimmed).genotypes(updatedGTs).make();
            } else {
                return null;
            }
        } else {
            result = originalVC;
        }


        // if it turned monomorphic then we either need to ignore or fix such sites
        // Note that the order of these actions matters and is different for polymorphic and monomorphic sites.
        // For polymorphic sites we need to make sure e.g. the SB tag is sent to the annotation engine and then removed later.
        // For monomorphic sites we need to make sure e.g. the hom ref genotypes are created and only then are passed to the annotation engine.
        // We could theoretically make 2 passes to re-create the genotypes, but that gets extremely expensive with large sample sizes.
        // Note that we also check depth because the previous conditions were also contingent on depth
        final boolean allowFallbackAD = outputHeader.hasFormatLine(VCFConstants.GENOTYPE_ALLELE_DEPTHS);
        if (result.isPolymorphicInSamples()  && result.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0) {
            // For polymorphic sites we need to make sure e.g. the SB tag is sent to the annotation engine and then removed later.
            final VariantContextBuilder vcBuilder = new VariantContextBuilder(result);
            //don't count sites with no depth and no confidence towards things like AN and InbreedingCoeff
            vcBuilder.genotypes(assignNoCallsAnnotationExcludedGenotypes(result.getGenotypes()));
            final VariantContext call = removeStaleGqSummaries(originalVC, vcBuilder.make());
            final VariantContext annotated = annotateOutput
                    ? annotationEngine.annotateContext(call, features, ref, null, a -> true) : call;
            return new VariantContextBuilder(annotated)
                    .genotypes(cleanupGenotypeAnnotations(annotated, false, keepSB, false, false, allowFallbackAD)).make();
        } else if (includeNonVariants) {
            // For monomorphic sites we need to make sure e.g. the hom ref genotypes are created and only then are passed to the annotation engine.
            final VariantContext cleaned = new VariantContextBuilder(result)
                    .genotypes(cleanupGenotypeAnnotations(result, true, false, preserveForcedCalls, preserveReferenceGq, allowFallbackAD)).make();
            final VariantContext preannotated = removeStaleGqSummaries(originalVC, cleaned);
            final boolean annotatePreservedCounts = preserveForcedCalls && !result.isVariant()
                    && annotationEngine.getInfoAnnotations().stream().anyMatch(ChromosomeCounts.class::isInstance);
            final VariantContext annotated = annotationEngine.annotateContext(preannotated, features, ref, null,
                    a -> annotationShouldBeSkippedForHomRefSites(a) || (annotatePreservedCounts && a instanceof ChromosomeCounts));
            // ChromosomeCounts omits AN when no genotypes are called. Keep the explicit zero on this path.
            return annotatePreservedCounts && !annotated.hasAttribute(VCFConstants.ALLELE_NUMBER_KEY)
                    ? new VariantContextBuilder(annotated).attribute(VCFConstants.ALLELE_NUMBER_KEY, 0).make()
                    : annotated;
        } else {
            return null;
        }
    }

    private VariantContext restorePhase(final VariantContext call, final VariantContext source, final Allele mergedReference) {
        if (call.getGenotypes().stream().noneMatch(GenotypeGVCFsEngine::hasPhysicalPhase)
                && (source == null || source.getGenotypes().stream().noneMatch(GenotypeGVCFsEngine::hasPhysicalPhase))) {
            return call;
        }
        final String pgtKey = GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY;
        final String pidKey = GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY;
        final String psKey = VCFConstants.PHASE_SET_KEY;
        final String description = physicalPhaseDescription(inputVCFHeader);
        final boolean indexed = INDEXED_PHASE_DESCRIPTION.equals(description);
        final boolean verifiesMaskedPhase = indexed
                && MASKED_INDEXED_PHASE_HEADER.equals(inputVCFHeader.getMetaDataLine(MASKED_INDEXED_PHASE_HEADER.getKey()));
        final boolean legacy = GATKVCFHeaderLines.getFormatLine(pgtKey).getDescription().equals(description)
                || "Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another".equals(description);
        final List<Allele> sourceAlleles = source == null ? List.of()
                : ReferenceConfidenceVariantContextMerger.remapAlleles(source, mergedReference);
        final List<Allele> outputAlleles = ReferenceConfidenceVariantContextMerger.remapAlleles(call, mergedReference);
        final List<Allele> concreteAlts = sourceAlleles.stream().filter(GenotypeGVCFsEngine::isConcreteAlt).toList();
        final GenotypesContext genotypes = GenotypesContext.create(call.getNSamples());
        for (final Genotype after : call.getGenotypes()) {
            final Genotype before = source == null ? null : source.getGenotype(after.getSampleName());
            if (!hasPhysicalPhase(after) && (before == null || !hasPhysicalPhase(before))) {
                genotypes.add(after);
                continue;
            }
            final Map<String, Object> attrs = new HashMap<>(after.getExtendedAttributes());
            attrs.remove(psKey);
            attrs.remove(pgtKey);
            attrs.remove(pidKey);
            final GenotypeBuilder builder = new GenotypeBuilder(after).phased(false);
            if (before != null && after.isCalled() && !after.isMixed() && before.getPloidy() == after.getPloidy()) {
                final List<Allele> ordered = before.getAlleles().stream()
                        .map(a -> a.isNoCall() ? a : sourceAlleles.get(source.getAlleleIndex(a))).toList();
                final List<Allele> written = after.getAlleles().stream()
                        .map(a -> outputAlleles.get(call.getAlleleIndex(a))).toList();
                final Object ps = before.getExtendedAttribute(psKey);
                final boolean explicitPS = ps != null && !ps.toString().equals(VCFConstants.MISSING_VALUE_v4);
                if (before.isPhased() && !ordered.contains(Allele.NO_CALL) && !ordered.contains(Allele.NON_REF_ALLELE)
                        && GenotypeUtils.sameAlleleCopies(ordered, written)) {
                    builder.alleles(ordered.stream().map(a -> call.getAlleles().get(outputAlleles.indexOf(a))).toList()).phased(true);
                    if (explicitPS) {
                        attrs.put(psKey, ps);
                    }
                }
                final Object sourcePgt = before.getExtendedAttribute(pgtKey);
                // CombineGVCFs checked these indexed slots against the called GT before masking it.
                // Keep #9545's restoration of their order and phase set before validating the emitted tag.
                final boolean verifiedMaskedCall = verifiesMaskedPhase && before.isNoCall() && before.isPhased()
                        && before.getPloidy() == 2 && !concreteAlts.isEmpty();
                if (verifiedMaskedCall && explicitPS && sourcePgt != null && phaseAttribute(before, pidKey) != null) {
                    final List<Allele> tagged = parseIndexedPhase(sourcePgt.toString(), sourceAlleles, before.getPloidy());
                    if (tagged != null && !tagged.contains(Allele.NON_REF_ALLELE)
                            && GenotypeUtils.sameAlleleCopies(tagged, written)) {
                        builder.alleles(tagged.stream().map(a -> call.getAlleles().get(outputAlleles.indexOf(a))).toList())
                                .phased(true).attribute(psKey, ps);
                        attrs.put(psKey, ps);
                    }
                }
                final String pgt = sourcePgt == null ? null : mapPhysicalPhase(source, sourceAlleles, before, call,
                        outputAlleles, builder.make(), concreteAlts, legacy, indexed, verifiesMaskedPhase, sourcePgt.toString());
                if (pgt != null) {
                    attrs.put(pgtKey, pgt);
                    if (before.hasExtendedAttribute(pidKey)) {
                        attrs.put(pidKey, before.getExtendedAttribute(pidKey));
                    }
                    // Some merged records carry valid phase tags while their input GT is a placeholder.
                    if (before.isNoCall() && explicitPS && !verifiedMaskedCall) {
                        if (!before.isPhased()) {
                            attrs.put(psKey, ps);
                        } else {
                            final List<Allele> decoded = indexed ? parseIndexedPhase(pgt, call.getAlleles(), after.getPloidy())
                                    : GenotypeUtils.decodeLegacyPhysicalPhase(pgt, call.getAlleles(), after.getAlleles(), false);
                            if (decoded != null && GenotypeUtils.sameAlleleCopies(decoded, after.getAlleles())) {
                                builder.alleles(decoded).phased(true);
                                attrs.put(psKey, ps);
                            }
                        }
                    }
                }
            }
            genotypes.add(builder.noAttributes().attributes(attrs).make());
        }
        return new VariantContextBuilder(call).genotypes(genotypes).make();
    }

    private static boolean hasPhysicalPhase(final Genotype genotype) {
        return genotype.isPhased() || genotype.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY)
                || genotype.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY)
                || genotype.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY);
    }

    private static VariantContext removeStaleGqSummaries(final VariantContext original, final VariantContext updated) {
        final String mean = GATKVCFConstants.GQ_MEAN_KEY;
        final String deviation = GATKVCFConstants.GQ_STDEV_KEY;
        if (!updated.hasAttribute(mean) && !updated.hasAttribute(deviation)) {
            return updated;
        }
        final long count = updated.getGenotypes().stream().filter(Genotype::hasGQ).count();
        // Compare sample values as well as the count to detect changes with the same number of GQs.
        if (count == 0 || count != original.getGenotypes().stream().filter(Genotype::hasGQ).count()
                || original.getGenotypes().stream().filter(Genotype::hasGQ).anyMatch(genotype -> {
                    final Genotype updatedGenotype = updated.getGenotype(genotype.getSampleName());
                    return updatedGenotype == null || updatedGenotype.getGQ() != genotype.getGQ();
                })) {
            return new VariantContextBuilder(updated).rmAttributes(List.of(mean, deviation)).make();
        }
        return count == 1 && updated.hasAttribute(deviation)
                ? new VariantContextBuilder(updated).rmAttribute(deviation).make() : updated;
    }

    private static boolean annotationShouldBeSkippedForHomRefSites(VariantAnnotation annotation) {
        return annotation instanceof RankSumTest || annotation instanceof RMSMappingQuality || annotation instanceof AS_RMSMappingQuality;
    }

    private GenotypesContext subsetAlleleSpecificFormatFields(final VCFHeader outputHeader, final GenotypesContext originalGs, final int[] relevantIndices) {
        final GenotypesContext newGTs = GenotypesContext.create(originalGs.size());
        for (final Genotype g : originalGs) {
            final GenotypeBuilder gb = new GenotypeBuilder(g);
            final Set<String> keys = g.getExtendedAttributes().keySet();
            for (final String key : keys) {
                final VCFFormatHeaderLine headerLine = outputHeader.getFormatHeaderLine(key);
                final Object attribute;
                if (headerLine.getCountType().equals(VCFHeaderLineCount.INTEGER) && headerLine.getCount() == 1) {
                    attribute = g.getAnyAttribute(key);
                }
                else {
                    attribute = ReferenceConfidenceVariantContextMerger.generateAnnotationValueVector(headerLine.getCountType(),
                            VariantContextGetters.attributeToList(g.getAnyAttribute(key)), relevantIndices);
                }
                gb.attribute(key, attribute);
            }
            newGTs.add(gb.make());
        }
        return newGTs;
    }

    /**
     * Add genotyping-based annotations to the new VC
     *
     * @param originalVC the original VC before genotype assignment
     * @param newVC the new non-null VC
     * @return a non-null VC
     */
    private VariantContext addGenotypingAnnotations(final VariantContext originalVC, final VariantContext newVC,
                                                    final boolean prunedDiploidLikelihoods, final boolean prunedGenotypeEvidence) {
        // we want to carry forward the attributes from the original VC but make sure to add the MLE-based annotations and any other annotations generated by the genotyper.
        final Map<String, Object> attrs = new LinkedHashMap<>(originalVC.getAttributes());
        if (prunedDiploidLikelihoods) {
            attrs.remove(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY);
            attrs.remove(GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY);
        }
        if (prunedDiploidLikelihoods || !newVC.hasLog10PError()) {
            attrs.remove(GATKVCFConstants.EXCESS_HET_KEY);
        }
        if (prunedGenotypeEvidence || !newVC.hasLog10PError()) {
            attrs.remove(GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY);
        }
        for (final String key : List.of(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY)) {
            attrs.remove(key);
            if (newVC.hasAttribute(key)) {
                attrs.put(key, newVC.getAttribute(key));
            }
        }
        if (!newVC.hasLog10PError()) {
            List.of(GATKVCFConstants.AS_QUAL_KEY, GATKVCFConstants.RAW_QUAL_APPROX_KEY, GATKVCFConstants.AS_RAW_QUAL_APPROX_KEY,
                    GATKVCFConstants.QUAL_BY_DEPTH_KEY, GATKVCFConstants.AS_QUAL_BY_DEPTH_KEY).forEach(attrs::remove);
        }
        if (newVC.hasAttribute(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY)) {
            attrs.put(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY, newVC.getAttribute(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY));
        }
        if (newVC.hasAttribute(GATKVCFConstants.AS_QUAL_KEY)) {
            attrs.put(GATKVCFConstants.AS_QUAL_KEY, newVC.getAttribute(GATKVCFConstants.AS_QUAL_KEY));
        }
        return new VariantContextBuilder(newVC).attributes(attrs).make();
    }

    /**
     * Re-genotype (and re-annotate) a combined genomic VC
     * @return a new VariantContext or null if the site turned monomorphic and we don't want such sites
     */
    private VariantContext regenotypeSomaticVC(final VariantContext originalVC, final ReferenceContext ref, final FeatureContext features, boolean includeNonVariants, double tlodThreshold, double sqThreshold, double afTolerance, final List<VariantContext> phaseSources) {
        Utils.nonNull(originalVC);

        final VariantContext result;
        if ( originalVC.isVariant()  && originalVC.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0 ) {
            result = callSomaticGenotypes(originalVC, tlodThreshold, sqThreshold, afTolerance, phaseSources);
        } else if (includeNonVariants) {
            result = restoreSomaticPhase(originalVC, phaseSources);
        } else {
            result = null;
        }
        return result;
    }

    /**
     * Drop low quality alleles and call genotypes
     * CombineGVCFs will convert calls to no-call (of varying ploidy, as is the case in somatic)
     *
     * @param vc input VariantContext with no-called genotypes
     * @return a VC with called genotypes and low quality alleles removed, may be null
     */
    private VariantContext callSomaticGenotypes(final VariantContext vc, double tlodThreshold, double sqThreshold, double afTolerance,
                                               final List<VariantContext> phaseSources) {
        final List<Genotype> newGenotypes = new ArrayList<>();
        final GenotypesContext genotypes = vc.getGenotypes();
        final double[] perAlleleLikelihoodSums = new double[vc.getAlleles().size()];  //needs the ref for the subsetting utils

        for(final Genotype g : genotypes) {
            GenotypeBuilder gb = new GenotypeBuilder(g);
            // First try to get SQ (Somatic Quality) values, if not available fall back to TLOD
            final boolean hasSQ = g.hasExtendedAttribute(GATKVCFConstants.SOMATIC_QUALITY_KEY);
            final String likelihoodKey = hasSQ ? GATKVCFConstants.SOMATIC_QUALITY_KEY : GATKVCFConstants.TUMOR_LOG_10_ODDS_KEY;
            final double[] likelihoodArray = VariantContextGetters.getAttributeAsDoubleArray(g, likelihoodKey, () -> null, 0.0);
            final double[] variantAFArray = VariantContextGetters.getAttributeAsDoubleArray(g, GATKVCFConstants.ALLELE_FRACTION_KEY, () -> null, 0.0);
            double variantAFtotal = 0;
            final List<Allele> calledAlleles = new ArrayList<>();
            for(int i = 0; i < vc.getAlleles().size()-1; i++) {
                variantAFtotal += variantAFArray[i];
                // Use sqThreshold for SQ values and tlodThreshold for TLOD values
                double threshold = hasSQ ? sqThreshold : tlodThreshold;
                if (likelihoodArray[i] > threshold) {
                    calledAlleles.add(vc.getAlternateAllele(i));
                    perAlleleLikelihoodSums[i+1] += likelihoodArray[i];
                }
            }
            //hack for weird Mutect2 ploidy -- if the variant is non-homoplasmic, call the reference allele too
            if(variantAFtotal < 1-afTolerance && (!g.hasAD() || g.getAD()[0] > 0)) {

                calledAlleles.add(0, vc.getReference());
            }
            //"ploidy" gets set according to the size of the alleles List in the Genotype
            gb.alleles(calledAlleles);
            newGenotypes.add(gb.make());
        }

        final VariantContextBuilder builder = new VariantContextBuilder(vc);
        final VariantContext regenotypedVC = builder.genotypes(newGenotypes).make();

        final int maxAltAlleles = genotypingEngine.getConfiguration().genotypeArgs.maxAlternateAlleles;
        List<Allele> allelesToKeep;

        //we need to make sure all alleles pass the threshold
        allelesToKeep = new ArrayList<>(perAlleleLikelihoodSums.length-1);
        allelesToKeep.add(vc.getReference());
        // Use the minimum of the two thresholds since perAlleleLikelihoodSums could contain a mix of SQ and TLOD values
        double minThreshold = Math.min(tlodThreshold, sqThreshold);
        for (int i = 1; i < perAlleleLikelihoodSums.length; i++) {
            if (perAlleleLikelihoodSums[i] > minThreshold) {
                allelesToKeep.add(vc.getAlternateAllele(i-1));
            }
        }

        if (regenotypedVC.getAlternateAlleles().size() > maxAltAlleles) {
            allelesToKeep = AlleleSubsettingUtils.filterToMaxNumberOfAltAllelesBasedOnScores(maxAltAlleles, allelesToKeep, perAlleleLikelihoodSums);
        }

        if (allelesToKeep.size() == 1) {
            return null;
        }

        //if we didn't drop alleles then we're done!
        if (allelesToKeep.size() == regenotypedVC.getAlleles().size()) {
            return restoreSomaticPhase(regenotypedVC, phaseSources);
        }

        final int[] relevantIndices = allelesToKeep.stream().mapToInt(a -> regenotypedVC.getAlleles().indexOf(a)).toArray();

        //do another pass over genotypes to drop the alleles that aren't called
        final GenotypesContext reducedGenotypes = AlleleSubsettingUtils.subsetSomaticAlleles(outputHeader, regenotypedVC.getGenotypes(), allelesToKeep, relevantIndices);
        final VariantContext subsetVC = builder.alleles(allelesToKeep).genotypes(reducedGenotypes).make();
        final VariantContext phasedSubset = restoreSomaticPhase(subsetVC, phaseSources);
        final VariantContext trimmedVC = GATKVariantContextUtils.trimAlleles(phasedSubset, true, true);
        if (GATKVariantContextUtils.isProperlyPolymorphic(trimmedVC)) {
            return trimmedVC;
        }
        else {
            return null;
        }
    }

    @VisibleForTesting
    static VariantContext restoreSomaticPhase(final VariantContext result,
                                              final List<VariantContext> sources) {
        final GenotypesContext restored = GenotypesContext.create(result.getNSamples());
        for (final Genotype after : result.getGenotypes()) {
            VariantContext source = null;
            for (final VariantContext record : sources) {
                if (record.hasGenotype(after.getSampleName())) {
                    if (source != null) {
                        source = null; // More than one exact-start record supplies this sample.
                        break;
                    }
                    source = record;
                }
            }
            restored.add(restoreGenotypePhase(after, result.getAlleles(), source));
        }
        return new VariantContextBuilder(result).genotypes(restored).make();
    }

    private static Genotype restoreGenotypePhase(final Genotype after, final List<Allele> resultAlleles,
                                                final VariantContext source) {
        Genotype before = source == null ? null : source.getGenotype(after.getSampleName());
        final String pgtKey = GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY;
        final String pidKey = GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY;
        final String psKey = VCFConstants.PHASE_SET_KEY;
        if (!after.isPhased() && !after.hasExtendedAttribute(pgtKey) && !after.hasExtendedAttribute(pidKey)
                && !after.hasExtendedAttribute(psKey) && (before == null ||
                (!before.isPhased() && !before.hasExtendedAttribute(pgtKey)))) {
            return after;
        }

        // Mutect2 reference-confidence GT can include one placeholder alongside the concrete copies.
        if (before != null && before.isPhased() && after.getPloidy() > 1
                && before.getPloidy() == after.getPloidy() + 1
                && before.getAlleles().contains(Allele.NON_REF_ALLELE)) {
            final List<Allele> concrete = before.getAlleles().stream()
                    .filter(allele -> !allele.equals(Allele.NON_REF_ALLELE)).collect(Collectors.toList());
            if (concrete.size() == after.getPloidy() && concrete.stream().allMatch(allele ->
                    allele.isCalled() && !allele.isSymbolic() && !allele.equals(Allele.SPAN_DEL))) {
                before = new GenotypeBuilder(before).alleles(concrete).make();
            }
        }

        final List<Allele> ordered = new ArrayList<>(2);
        if (before != null && before.getPloidy() == after.getPloidy() && after.getPloidy() > 0) {
            for (final Allele allele : before.getAlleles()) {
                final int index = resultAlleles.indexOf(allele);
                if (!allele.isCalled() || allele.equals(Allele.NON_REF_ALLELE) || index < 0) {
                    break;
                }
                ordered.add(resultAlleles.get(index));
            }
        }
        final boolean sameCall = !ordered.isEmpty() && ordered.size() == after.getPloidy() && ordered.stream().allMatch(allele ->
                Collections.frequency(ordered, allele) == Collections.frequency(after.getAlleles(), allele));
        final boolean phased = sameCall && before.isPhased();
        final GenotypeBuilder builder = new GenotypeBuilder(after).phased(phased);
        final Map<String, Object> attributes = new HashMap<>(after.getExtendedAttributes());
        attributes.remove(pgtKey);
        attributes.remove(pidKey);
        attributes.remove(psKey);
        if (phased) {
            builder.alleles(ordered);
            if (before.hasExtendedAttribute(psKey)) {
                attributes.put(psKey, before.getExtendedAttribute(psKey));
            }
        }
        if (sameCall && before.hasExtendedAttribute(pgtKey)) {
            final String pgt = mapPhysicalPhase(source, before, String.valueOf(before.getExtendedAttribute(pgtKey)));
            if (pgt != null) {
                attributes.put(pgtKey, pgt);
                if (before.hasExtendedAttribute(pidKey)) {
                    attributes.put(pidKey, before.getExtendedAttribute(pidKey));
                }
            }
        }
        return builder.noAttributes().attributes(attributes).make();
    }

    private static String mapPhysicalPhase(final VariantContext source, final Genotype before, final String pgt) {
        if (before.getPloidy() != 2) {
            return null;
        }
        final List<Allele> siteAlts = source.getAlternateAlleles().stream()
                .filter(a -> !a.isSymbolic() && !a.equals(Allele.SPAN_DEL))
                .filter(before.getAlleles()::contains).collect(Collectors.toList());
        if (siteAlts.size() != 1) {
            return null;
        }
        // Physical phase describes the site-specific ALT. A spanning deletion counts as 0 here.
        if (pgt.equals("0|1") || pgt.equals("1|0") || pgt.equals("1|1")) {
            if (before.isHet()) {
                final Allele alt = siteAlts.get(0);
                final String expected = (before.getAllele(0).equals(alt) ? "1" : "0") + "|"
                        + (before.getAllele(1).equals(alt) ? "1" : "0");
                final int calledAltCopies = (before.getAllele(0).equals(alt) ? 1 : 0)
                        + (before.getAllele(1).equals(alt) ? 1 : 0);
                final int pgtAltCopies = (pgt.charAt(0) == '1' ? 1 : 0)
                        + (pgt.charAt(2) == '1' ? 1 : 0);
                if (calledAltCopies != pgtAltCopies) {
                    return null;
                }
                return !before.isPhased() || pgt.equals(expected) ? pgt : null;
            }
            return pgt;
        }
        if (!before.isPhased()) {
            return null;
        }
        final Allele left = before.getAllele(0);
        final Allele right = before.getAllele(1);
        final String indexed = source.getAlleleIndex(left) + "|" + source.getAlleleIndex(right);
        if (pgt.equals(indexed)) {
            final Allele alt = siteAlts.get(0);
            return (left.equals(alt) ? "1" : "0") + "|" + (right.equals(alt) ? "1" : "0");
        }
        return null;
    }

    // Preserve all-sites selection. In a single-sample locus traversal, an exact-start record also takes
    // precedence over spanning records so the same sample's depth is not counted again.
    private List<VariantContext> getVariantSubsetToProcess(final Locatable loc, final List<VariantContext> preProcessedVariants,
                                                          final boolean outputNonVariants) {
        final boolean singleSample = inputVCFHeader.getNGenotypeSamples() == 1;
        final boolean selectExactStart = includeNonVariants || (preProcessedVariants.size() > 1 && singleSample);
        final boolean rejectDuplicateStarts = includeNonVariants || (outputNonVariants && singleSample);
        if (selectExactStart || rejectDuplicateStarts) {
            final List<VariantContext> matchingStart =
                    preProcessedVariants.stream().filter(vc -> vc.getStart() == loc.getStart()).collect(Collectors.toList());
            if (selectExactStart && matchingStart.size() == 1) {
                return matchingStart;
            }
            if (rejectDuplicateStarts && matchingStart.size() > 1) {
                throw new IllegalStateException(
                        String.format(
                                "Variant input contains more than one variant starting at location: %s",
                                new SimpleInterval(matchingStart.get(0))));
            }
        }
        return preProcessedVariants;
    }

    private static List<VariantContext> selectCohortLocusGenotypes(final Locatable loc, final List<VariantContext> variants) {
        final List<VariantContext> exactStarts = variants.stream().filter(vc -> vc.getStart() == loc.getStart())
                .collect(Collectors.toList());
        if (exactStarts.size() != 1) {
            return variants;
        }
        final VariantContext exact = exactStarts.get(0);
        // An explicit no-call is still a genotype at this locus. An unavailable GT supplies no ploidy.
        final Set<String> exactSamples = exact.getGenotypes().stream().filter(Genotype::isAvailable)
                .map(Genotype::getSampleName).collect(Collectors.toSet());
        if (exactSamples.isEmpty()) {
            return variants;
        }
        // A sample absent at the exact start can use one spanning source. Two do not establish
        // which likelihood vector to use, so leave that sample missing.
        final Map<String, Long> spanningCounts = variants.stream().filter(vc -> vc != exact)
                .flatMap(vc -> vc.getGenotypes().stream()).filter(Genotype::isAvailable)
                .filter(gt -> !exactSamples.contains(gt.getSampleName()))
                .collect(Collectors.groupingBy(Genotype::getSampleName, Collectors.counting()));

        final List<VariantContext> selected = new ArrayList<>(variants.size());
        for (final VariantContext vc : variants) {
            final Set<String> retained = vc == exact ? exactSamples : vc.getGenotypes().stream().filter(Genotype::isAvailable)
                    .map(Genotype::getSampleName).filter(sample -> spanningCounts.getOrDefault(sample, 0L) == 1)
                    .collect(Collectors.toSet());
            if (!retained.isEmpty()) {
                // Rebuild depth from the retained genotypes. Site-wide aggregates without per-sample
                // evidence cannot be split. Only the unique exact start supplies INFO annotations.
                selected.add(retained.size() == vc.getNSamples() ? vc : new VariantContextBuilder(vc.subContextFromSamples(retained, false))
                        .rmAttributes(List.of(VCFConstants.DEPTH_KEY, VCFConstants.RMS_MAPPING_QUALITY_KEY,
                                GATKVCFConstants.RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, GATKVCFConstants.RAW_RMS_MAPPING_QUALITY_DEPRECATED,
                                GATKVCFConstants.MAPPING_QUALITY_DEPTH_DEPRECATED, GATKVCFConstants.AS_RAW_RMS_MAPPING_QUALITY_KEY,
                                GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY, GATKVCFConstants.AS_SB_TABLE_KEY,
                                GATKVCFConstants.AS_FISHER_STRAND_KEY, GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY,
                                GATKVCFConstants.AS_RAW_BASE_QUAL_RANK_SUM_KEY, GATKVCFConstants.AS_BASE_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.AS_RAW_MAP_QUAL_RANK_SUM_KEY, GATKVCFConstants.AS_MAP_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.AS_RAW_READ_POS_RANK_SUM_KEY, GATKVCFConstants.AS_READ_POS_RANK_SUM_KEY,
                                GATKVCFConstants.BASE_QUAL_RANK_SUM_KEY, GATKVCFConstants.MAP_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.READ_POS_RANK_SUM_KEY, GATKVCFConstants.CLIPPING_RANK_SUM_KEY,
                                GATKVCFConstants.LIKELIHOOD_RANK_SUM_KEY, GATKVCFConstants.FISHER_STRAND_KEY,
                                GATKVCFConstants.STRAND_ODDS_RATIO_KEY, GATKVCFConstants.N_COUNT_KEY,
                                GATKVCFConstants.HAPLOTYPE_SCORE_KEY, GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY,
                                GATKVCFConstants.VARIANT_DEPTH_KEY, GATKVCFConstants.RAW_QUAL_APPROX_KEY,
                                GATKVCFConstants.GQ_MEAN_KEY, GATKVCFConstants.GQ_STDEV_KEY,
                                GATKVCFConstants.INBREEDING_COEFFICIENT_KEY, GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY)).make());
            }
        }
        return selected;
    }

    /**
     * Creates a StandardCallerArgumentCollection with appropriate values filled in from the arguments in this walker
     */
    private StandardCallerArgumentCollection createMinimalArgs(final boolean forceOutput) {
        final StandardCallerArgumentCollection args = new StandardCallerArgumentCollection();
        args.genotypeArgs = genotypeArgs.clone();

        //keep hom ref calls even if no PLs
        args.genotypeArgs.genotypeAssignmentMethod = GenotypeAssignmentMethod.PREFER_PLS;

        //whether to emit non-variant sites is not contained in genotypeArgs and must be passed to args separately
        //Note: GATK3 uses OutputMode.EMIT_ALL_CONFIDENT_SITES when includeNonVariants is requested
        //GATK4 uses EMIT_ALL_ACTIVE_SITES to ensure LowQual sites are emitted.
        args.outputMode = forceOutput ? OutputMode.EMIT_ALL_ACTIVE_SITES : OutputMode.EMIT_VARIANTS_ONLY;
        return args;
    }

    /**
     * Create a VCF header in the writer
     *
     * @param vcfWriter
     * @return a VCF writer

     */
    public VariantContextWriter setupVCFWriter(Set<VCFHeaderLine> defaultToolVCFHeaderLines, boolean keepCombined, DbsnpArgumentCollection dbsnp, VariantContextWriter vcfWriter) {
        final Set<VCFHeaderLine> headerLines = new LinkedHashSet<>(inputVCFHeader.getMetaDataInInputOrder());
        headerLines.addAll(defaultToolVCFHeaderLines);
        headerLines.removeIf(line -> line.getKey().equals(MASKED_INDEXED_PHASE_HEADER.getKey()));

        // Remove GCVFBlocks
        headerLines.removeIf(vcfHeaderLine -> vcfHeaderLine.getKey().startsWith(GVCF_BLOCK));

        headerLines.addAll(annotationEngine.getVCFAnnotationDescriptions(false));
        headerLines.addAll(genotypingEngine.getAppropriateVCFInfoHeaders());

        // add headers for annotations added by this tool
        headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.MLE_ALLELE_COUNT_KEY));
        headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY));
        headerLines.add(GATKVCFHeaderLines.getFormatLine(GATKVCFConstants.REFERENCE_GENOTYPE_QUALITY));
        headerLines.add(VCFStandardHeaderLines.getInfoLine(VCFConstants.DEPTH_KEY));   // needed for gVCFs without DP tags
        if (keepCombined) {
            headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.AS_QUAL_KEY));
            headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.AS_RAW_QUAL_APPROX_KEY));
        }
        if ( dbsnp.dbsnp != null  ) {
            VCFStandardHeaderLines.addStandardInfoLines(headerLines, true, VCFConstants.DBSNP_KEY);
        }
        headerLines.add(GATKVCFHeaderLines.getFilterLine(GATKVCFConstants.LOW_QUAL_FILTER_NAME));

        final Set<String> sampleNameSet = samples.asSetOfSamples();
        outputHeader = new VCFHeader(headerLines, new TreeSet<>(sampleNameSet));
        vcfWriter.writeHeader(outputHeader);

        return vcfWriter;
    }


    /**
     * Cleans up genotype-level annotations that need to be updated.
     * 1. move MIN_DP to DP if present
     * 2. propagate DP to AD if missing and AD is declared in the output header
     * 3. remove SB if present
     * 4. move GQ to RGQ if the site is monomorphic
     *
     * @param vc            the VariantContext with the Genotypes to fix
     * @param createRefGTs  if true we will also create proper hom ref genotypes since we assume the site is monomorphic
     * @param keepSB        keep value of SB attribute
     * @return a new set of Genotypes
     */
    @VisibleForTesting
    static List<Genotype> cleanupGenotypeAnnotations(final VariantContext vc, final boolean createRefGTs, final boolean keepSB) {
        return cleanupGenotypeAnnotations(vc, createRefGTs, keepSB, false);
    }

    @VisibleForTesting
    static List<Genotype> cleanupGenotypeAnnotations(final VariantContext vc, final boolean createRefGTs,
                                                     final boolean keepSB, final boolean preserveForcedCalls) {
        return cleanupGenotypeAnnotations(vc, createRefGTs, keepSB, preserveForcedCalls, preserveForcedCalls, true);
    }

    private static List<Genotype> cleanupGenotypeAnnotations(final VariantContext vc, final boolean createRefGTs,
                                                            final boolean keepSB, final boolean preserveForcedCalls,
                                                            final boolean preserveReferenceGq, final boolean allowFallbackAD) {
        final GenotypesContext oldGTs = vc.getGenotypes();
        final List<Genotype> recoveredGs = new ArrayList<>(oldGTs.size());
        for ( final Genotype oldGT : oldGTs ) {
            final Map<String, Object> attrs = new HashMap<>(oldGT.getExtendedAttributes());

            final GenotypeBuilder builder = new GenotypeBuilder(oldGT);
            int depth = oldGT.hasDP() ? oldGT.getDP() : 0;

            // move the MIN_DP to DP
            if ( oldGT.hasExtendedAttribute(GATKVCFConstants.MIN_DP_FORMAT_KEY) ) {
                depth = parseInt(oldGT.getAnyAttribute(GATKVCFConstants.MIN_DP_FORMAT_KEY));
                builder.DP(depth);
                attrs.remove(GATKVCFConstants.MIN_DP_FORMAT_KEY);
            }

            if ( !keepSB ) {
                attrs.remove(GATKVCFConstants.STRAND_BIAS_BY_SAMPLE_KEY);
            }

            // Unresolved copies do not provide reference-depth evidence.
            if (allowFallbackAD && !oldGT.hasAD() && oldGT.isCalled() && !oldGT.isMixed() && vc.isVariant() && depth > 0) {
                final int[] AD = new int[vc.getNAlleles()];
                AD[0] = depth;
                builder.AD(AD);
            }

            final boolean preserveCall = preserveForcedCalls && (oldGT.isMixed()
                    || oldGT.isNoCall() && !oldGT.hasGQ() && !oldGT.hasPL()
                    || preserveReferenceGq && oldGT.isHomRef() && oldGT.getPloidy() != 2 && oldGT.getGQ() > 0 && !oldGT.hasPL());
            if (createRefGTs && !preserveCall) {
                 //keep 0 depth samples and 0 GQ samples as no-call
                if (depth > 0 && oldGT.hasGQ()) {
                    if (oldGT.getGQ() > 0) {
                        final List<Allele> refAlleles = Collections.nCopies(oldGT.getPloidy(), vc.getReference());
                        builder.alleles(refAlleles);
                    } else {
                        builder.alleles(Collections.nCopies(oldGT.getPloidy(),Allele.NO_CALL));
                    }

                    // move the GQ to RGQ
                    builder.noGQ();
                    attrs.put(GATKVCFConstants.REFERENCE_GENOTYPE_QUALITY, oldGT.getGQ());
                } else {
                    builder.alleles(Collections.nCopies(oldGT.getPloidy(),Allele.NO_CALL));
                    builder.noGQ().noDP();
                }

                // also, the PLs are technically no longer usable
                builder.noPL();
            }

            recoveredGs.add(builder.noAttributes().attributes(attrs).make());
        }
        return recoveredGs;
    }

    /**
     *  Does this genotype look like it has no reads and should be excluded from annotations?
     */
    static boolean excludeFromAnnotations(Genotype oldGT) {
        return (oldGT.isHomRef() || oldGT.isNoCall())
                && (!oldGT.hasDP() || oldGT.getDP() == 0)
                && oldGT.hasGQ() && oldGT.getGQ() == 0;
    }

    /**
     *  for GQ0 hom-refs that have no data, turn them back into no-calls so they don't affect the INFO annotations
     */
    private List<Genotype> assignNoCallsAnnotationExcludedGenotypes(final GenotypesContext genotypes) {
        final List<Genotype> returnList = new ArrayList<>();
        for (final Genotype oldGT : genotypes) {
            //convert GQ0s that were reblocked back to no-calls for better AN and InbreedingCoeff annotations
            if (excludeFromAnnotations(oldGT)) {
                final GenotypeBuilder builder = new GenotypeBuilder(oldGT);
                builder.alleles(Collections.nCopies(oldGT.getPloidy(), Allele.NO_CALL));
                returnList.add(builder.make());
            } else {
                returnList.add(oldGT);
            }

        }
        return returnList;
    }


    private static int parseInt(Object attribute){
        if( attribute instanceof String) {
            return Integer.parseInt((String)attribute);
        } else if ( attribute instanceof Number){
            return ((Number) attribute).intValue();
        } else {
            throw new IllegalArgumentException("Expected a Number or a String but found something else.");
        }
    }
}
