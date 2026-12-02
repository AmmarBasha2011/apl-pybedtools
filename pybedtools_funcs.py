"""مولّد تلقائياً — مكتبة pybedtools لـ APL.

أدوات BED.

كل الأسماء وُلّدت آلياً من معرّفات الحزمة الحقيقية pybedtools، وتُرجم كل اسم إلى مسار
Python كامل. كل عنصر يشير إلى كائن Python حقيقي في الحزمة.
"""

import re

PYBEDTOOLS_FUNCS = {
    "بايبيدتولز_إحصاءات_عشوائي_تقاطع": "pybedtools.stats.random_intersection",
    "بايبيدتولز_إحصاءات_عشوائي_تقاطع_ب": "pybedtools.stats.random_intersection_bp",
    "بايبيدتولز_إحصاءات_عشوائي_جاكارد": "pybedtools.stats.random_jaccard",
    "بايبيدتولز_باراليل_باراليل_ابلي": "pybedtools.parallel.parallel_apply",
    "بايبيدتولز_بيدتول_BAM": "pybedtools.bedtool.BAM",
    "بايبيدتولز_بيدتول_BAM_التالي": "pybedtools.bedtool.BAM.next",
    "بايبيدتولز_بيدتول_بيد_تول": "pybedtools.bedtool.BedTool",
    "بايبيدتولز_بيدتول_بيد_تول_أي_هيتس": "pybedtools.bedtool.BedTool.any_hits",
    "بايبيدتولز_بيدتول_بيد_تول_إجمالي_كوفيراج": "pybedtools.bedtool.BedTool.total_coverage",
    "بايبيدتولز_بيدتول_بيد_تول_إلى_داتافرام": "pybedtools.bedtool.BedTool.to_dataframe",
    "بايبيدتولز_بيدتول_بيد_تول_ابسولوت_ديستانك": "pybedtools.bedtool.BedTool.absolute_distance",
    "بايبيدتولز_بيدتول_بيد_تول_احذف_تيمبوراري_هيستوري": "pybedtools.bedtool.BedTool.delete_temporary_history",
    "بايبيدتولز_بيدتول_بيد_تول_اس_ينتيرفالفيل": "pybedtools.bedtool.BedTool.as_intervalfile",
    "بايبيدتولز_بيدتول_بيد_تول_انوتات": "pybedtools.bedtool.BedTool.annotate",
    "بايبيدتولز_بيدتول_بيد_تول_باراليل_ابلي": "pybedtools.bedtool.BedTool.parallel_apply",
    "بايبيدتولز_بيدتول_بيد_تول_بجزيب": "pybedtools.bedtool.BedTool.bgzip",
    "بايبيدتولز_بيدتول_بيد_تول_برينت_تسلسل": "pybedtools.bedtool.BedTool.print_sequence",
    "بايبيدتولز_بيدتول_بيد_تول_تابيكس": "pybedtools.bedtool.BedTool.tabix",
    "بايبيدتولز_بيدتول_بيد_تول_تابيكس_كونتيجس": "pybedtools.bedtool.BedTool.tabix_contigs",
    "بايبيدتولز_بيدتول_بيد_تول_تابيكس_ينتيرفالس": "pybedtools.bedtool.BedTool.tabix_intervals",
    "بايبيدتولز_بيدتول_بيد_تول_ترونكات_إلى_تشروم": "pybedtools.bedtool.BedTool.truncate_to_chrom",
    "بايبيدتولز_بيدتول_بيد_تول_تسلسل": "pybedtools.bedtool.BedTool.seq",
    "بايبيدتولز_بيدتول_بيد_تول_تشيك_جينوم": "pybedtools.bedtool.BedTool.check_genome",
    "بايبيدتولز_بيدتول_بيد_تول_ذيل": "pybedtools.bedtool.BedTool.tail",
    "بايبيدتولز_بيدتول_بيد_تول_رأس": "pybedtools.bedtool.BedTool.head",
    "بايبيدتولز_بيدتول_بيد_تول_راندومستاتس": "pybedtools.bedtool.BedTool.randomstats",
    "بايبيدتولز_بيدتول_بيد_تول_راندومينتيرسيكتيون": "pybedtools.bedtool.BedTool.randomintersection",
    "بايبيدتولز_بيدتول_بيد_تول_راندومينتيرسيكتيون_ب": "pybedtools.bedtool.BedTool.randomintersection_bp",
    "بايبيدتولز_بيدتول_بيد_تول_ريلاتيف_ديستانك": "pybedtools.bedtool.BedTool.relative_distance",
    "بايبيدتولز_بيدتول_بيد_تول_ساف_سيقس": "pybedtools.bedtool.BedTool.save_seqs",
    "بايبيدتولز_بيدتول_بيد_تول_صفّي": "pybedtools.bedtool.BedTool.filter",
    "بايبيدتولز_بيدتول_بيد_تول_ضبط_تشرومسيزيس": "pybedtools.bedtool.BedTool.set_chromsizes",
    "بايبيدتولز_بيدتول_بيد_تول_عدد": "pybedtools.bedtool.BedTool.count",
    "بايبيدتولز_بيدتول_بيد_تول_عدد_هيتس": "pybedtools.bedtool.BedTool.count_hits",
    "بايبيدتولز_بيدتول_بيد_تول_عشوائي_جاكارد": "pybedtools.bedtool.BedTool.random_jaccard",
    "بايبيدتولز_بيدتول_بيد_تول_عشوائي_وب": "pybedtools.bedtool.BedTool.random_op",
    "بايبيدتولز_بيدتول_بيد_تول_عند": "pybedtools.bedtool.BedTool.at",
    "بايبيدتولز_بيدتول_بيد_تول_فروم_داتافرام": "pybedtools.bedtool.BedTool.from_dataframe",
    "بايبيدتولز_بيدتول_بيد_تول_فيتوريس": "pybedtools.bedtool.BedTool.features",
    "بايبيدتولز_بيدتول_بيد_تول_فيشير": "pybedtools.bedtool.BedTool.fisher",
    "بايبيدتولز_بيدتول_بيد_تول_فيلد_عدد": "pybedtools.bedtool.BedTool.field_count",
    "بايبيدتولز_بيدتول_بيد_تول_قسّم": "pybedtools.bedtool.BedTool.split",
    "بايبيدتولز_بيدتول_بيد_تول_كل_هيتس": "pybedtools.bedtool.BedTool.all_hits",
    "بايبيدتولز_بيدتول_بيد_تول_كوت": "pybedtools.bedtool.BedTool.cut",
    "بايبيدتولز_بيدتول_بيد_تول_كولورماب_نورماليز": "pybedtools.bedtool.BedTool.colormap_normalize",
    "بايبيدتولز_بيدتول_بيد_تول_ليفتوفير": "pybedtools.bedtool.BedTool.liftover",
    "بايبيدتولز_بيدتول_بيد_تول_هاندل_كوارجس": "pybedtools.bedtool.BedTool.handle_kwargs",
    "بايبيدتولز_بيدتول_بيد_تول_يتش": "pybedtools.bedtool.BedTool.each",
    "بايبيدتولز_بيدتول_بيد_تول_ينترونس": "pybedtools.bedtool.BedTool.introns",
    "بايبيدتولز_بيدتول_هيستوري": "pybedtools.bedtool.History",
    "بايبيدتولز_بيدتول_هيستوري_ستيب": "pybedtools.bedtool.HistoryStep",
    "بايبيدتولز_بيدتول_يكسامبل_بيدتول": "pybedtools.bedtool.example_bedtool",
    "بايبيدتولز_تشيك_فور_بيدتولس": "pybedtools.check_for_bedtools",
    "بايبيدتولز_حمّل_مسار_إعداد": "pybedtools.load_path_config",
    "بايبيدتولز_ديبوج_نمط": "pybedtools.debug_mode",
    "بايبيدتولز_فيتوريفونكس_فريد_ID": "pybedtools.featurefuncs.UniqueID",
    "بايبيدتولز_فيليناميس_بيانات_دير": "pybedtools.filenames.data_dir",
    "بايبيدتولز_فيليناميس_قائمة_يكسامبل_فيليس": "pybedtools.filenames.list_example_files",
    "بايبيدتولز_فيليناميس_يكسامبل_فيلينام": "pybedtools.filenames.example_filename",
    "بايبيدتولز_كبيدتولس_اتريبوتيس": "pybedtools.cbedtools.Attributes",
    "بايبيدتولز_كبيدتولس_بيد_تولس_ملف_خطأ": "pybedtools.cbedtools.BedToolsFileError",
    "بايبيدتولز_كبيدتولس_مالفورميد_بيد_سطر_خطأ": "pybedtools.cbedtools.MalformedBedLineError",
    "بايبيدتولز_كبيدتولس_ينتيرفال": "pybedtools.cbedtools.Interval",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ألحق": "pybedtools.cbedtools.Interval.append",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ديبارس_اترس": "pybedtools.cbedtools.Interval.deparse_attrs",
    "بايبيدتولز_كبيدتولس_ينتيرفال_مكرر": "pybedtools.cbedtools.IntervalIterator",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف": "pybedtools.cbedtools.IntervalFile",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_أي_هيتس": "pybedtools.cbedtools.IntervalFile.any_hits",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_ابحث": "pybedtools.cbedtools.IntervalFile.seek",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_حمّل_ينتو_طبّق": "pybedtools.cbedtools.IntervalFile.loadIntoMap",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_ريويند": "pybedtools.cbedtools.IntervalFile.rewind",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_عدد_هيتس": "pybedtools.cbedtools.IntervalFile.count_hits",
    "بايبيدتولز_كبيدتولس_ينتيرفال_ملف_كل_هيتس": "pybedtools.cbedtools.IntervalFile.all_hits",
    "بايبيدتولز_كونتريب_بلوتينج_بيد_تولس_ديمو": "pybedtools.contrib.plotting.BedToolsDemo",
    "بايبيدتولز_كونتريب_بلوتينج_بيد_تولس_ديمو_بلوت": "pybedtools.contrib.plotting.BedToolsDemo.plot",
    "بايبيدتولز_كونتريب_بلوتينج_بيناري_سوماري": "pybedtools.contrib.plotting.binary_summary",
    "بايبيدتولز_كونتريب_بلوتينج_بيناري_هيتماب": "pybedtools.contrib.plotting.BinaryHeatmap",
    "بايبيدتولز_كونتريب_بلوتينج_بيناري_هيتماب_2": "pybedtools.contrib.plotting.binary_heatmap",
    "بايبيدتولز_كونتريب_بلوتينج_بيناري_هيتماب_بلوت": "pybedtools.contrib.plotting.BinaryHeatmap.plot",
    "بايبيدتولز_كونتريب_بلوتينج_تراك": "pybedtools.contrib.plotting.Track",
    "بايبيدتولز_كونتريب_بلوتينج_تراك_جلب_كسليمس": "pybedtools.contrib.plotting.Track.get_xlims",
    "بايبيدتولز_كونتريب_بلوتينج_تراك_ضبط": "pybedtools.contrib.plotting.Track.set",
    "بايبيدتولز_كونتريب_بلوتينج_تراك_كوليكتيون": "pybedtools.contrib.plotting.TrackCollection",
    "بايبيدتولز_كونتريب_بلوتينج_تراك_كوليكتيون_بلوت": "pybedtools.contrib.plotting.TrackCollection.plot",
    "بايبيدتولز_كونتريب_بلوتينج_رتّب_بيناري_ماتريكس": "pybedtools.contrib.plotting.sort_binary_matrix",
    "بايبيدتولز_كونتريب_بلوتينج_كونفيجوريد_بيد_تولس_ديمو": "pybedtools.contrib.plotting.ConfiguredBedToolsDemo",
    "بايبيدتولز_كونتريب_بيجبيد_بيجبيد": "pybedtools.contrib.bigbed.bigbed",
    "بايبيدتولز_كونتريب_بيجبيد_بيجبيد_إلى_بيد": "pybedtools.contrib.bigbed.bigbed_to_bed",
    "بايبيدتولز_كونتريب_بيجويج_بام_إلى_بيجويج": "pybedtools.contrib.bigwig.bam_to_bigwig",
    "بايبيدتولز_كونتريب_بيجويج_بيجويج_إلى_بيدجراف": "pybedtools.contrib.bigwig.bigwig_to_bedgraph",
    "بايبيدتولز_كونتريب_بيجويج_بيدجراف_إلى_بيجويج": "pybedtools.contrib.bigwig.bedgraph_to_bigwig",
    "بايبيدتولز_كونتريب_بيجويج_مابيد_اقرأ_عدد": "pybedtools.contrib.bigwig.mapped_read_count",
    "بايبيدتولز_كونتريب_بيجويج_ويج_إلى_بيجويج": "pybedtools.contrib.bigwig.wig_to_bigwig",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس": "pybedtools.contrib.intersection_matrix.IntersectionMatrix",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_أضف_رو": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.add_row",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_إنشاء_ماتريكس": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.create_matrix",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_برينت_ماتريكس": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.print_matrix",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_جلب_رو": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.get_row",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_دون": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.done",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_تقاطع_ماتريكس_شغّل_اند_أدرج": "pybedtools.contrib.intersection_matrix.IntersectionMatrix.run_and_insert",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_جلب_اسم": "pybedtools.contrib.intersection_matrix.get_name",
    "بايبيدتولز_كونتريب_تقاطع_ماتريكس_نو": "pybedtools.contrib.intersection_matrix.now",
    "بايبيدتولز_كونتريب_فين_ماكير_ترونكاتور": "pybedtools.contrib.venn_maker.truncator",
    "بايبيدتولز_كونتريب_فين_ماكير_فين_ماكير": "pybedtools.contrib.venn_maker.venn_maker",
    "بايبيدتولز_كونتريب_فين_ماكير_كلينيد_ينتيرسيكت": "pybedtools.contrib.venn_maker.cleaned_intersect",
    "بايبيدتولز_كونتريب_لونج_مدى_ينتيراكتيون_تاج_بيدب": "pybedtools.contrib.long_range_interaction.tag_bedpe",
    "بايبيدتولز_كونتريب_لونج_مدى_ينتيراكتيون_سيس_ترانس_ينتيراكتيونس": "pybedtools.contrib.long_range_interaction.cis_trans_interactions",
    "بايبيدتولز_هيلبيرس_BED_تولس_خطأ": "pybedtools.helpers.BEDToolsError",
    "بايبيدتولز_هيلبيرس_أغلق_ور_احذف": "pybedtools.helpers.close_or_delete",
    "بايبيدتولز_هيلبيرس_استدعاء_بيدتولس": "pybedtools.helpers.call_bedtools",
    "بايبيدتولز_هيلبيرس_بيبيدتولس_خطأ": "pybedtools.helpers.pybedtoolsError",
    "بايبيدتولز_هيلبيرس_تشرومسيزيس": "pybedtools.helpers.chromsizes",
    "بايبيدتولز_هيلبيرس_تشرومسيزيس_إلى_ملف": "pybedtools.helpers.chromsizes_to_file",
    "بايبيدتولز_هيلبيرس_جد_تاجيد": "pybedtools.helpers.find_tagged",
    "بايبيدتولز_هيلبيرس_جلب_بيدتولس_مسار": "pybedtools.helpers.get_bedtools_path",
    "بايبيدتولز_هيلبيرس_جلب_تشرومسيزيس_فروم_جينوميبي": "pybedtools.helpers.get_chromsizes_from_genomepy",
    "بايبيدتولز_هيلبيرس_جلب_تشرومسيزيس_فروم_وكسك": "pybedtools.helpers.get_chromsizes_from_ucsc",
    "بايبيدتولز_هيلبيرس_جلب_تيمبدير": "pybedtools.helpers.get_tempdir",
    "بايبيدتولز_هيلبيرس_جلب_ينكلوديس": "pybedtools.helpers.get_includes",
    "بايبيدتولز_هيلبيرس_خطأ": "pybedtools.helpers.Error",
    "بايبيدتولز_هيلبيرس_ضبط_R_مسار": "pybedtools.helpers.set_R_path",
    "بايبيدتولز_هيلبيرس_ضبط_بيدتولس_مسار": "pybedtools.helpers.set_bedtools_path",
    "بايبيدتولز_هيلبيرس_ضبط_تيمبدير": "pybedtools.helpers.set_tempdir",
    "بايبيدتولز_هيلبيرس_فيشير_اوتبوت": "pybedtools.helpers.FisherOutput",
    "بايبيدتولز_هيلبيرس_قسّم_اوتبوت": "pybedtools.helpers.SplitOutput",
    "بايبيدتولز_هيلبيرس_كلينوب": "pybedtools.helpers.cleanup",
    "بايبيدتولز_هيلبيرس_ن_افتح_فدس": "pybedtools.helpers.n_open_fds",
    "بايبيدتولز_هيلبيرس_نص_إلى_ينتيرفال": "pybedtools.helpers.string_to_interval",
    "بايبيدتولز_هيلبيرس_يس_BAM": "pybedtools.helpers.isBAM",
    "بايبيدتولز_هيلبيرس_يس_BGZIP": "pybedtools.helpers.isBGZIP",
    "بايبيدتولز_هيلبيرس_يس_CRAM": "pybedtools.helpers.isCRAM",
    "بايبيدتولز_هيلبيرس_يس_GZIP": "pybedtools.helpers.isGZIP",
    "بايبيدتولز_هيلبيرس_ينتيرنيت_عند": "pybedtools.helpers.internet_on",
    "بايبيدتولز_ينتيرفال_ريدوسير": "pybedtools.interval_reducer",
    "بايبيدتولز_ينتيرفال_كونستروكتور": "pybedtools.interval_constructor",
}

PYBEDTOOLS_CONSTS = {
    "بايبيدتولز_بيدتول_TYPE_تشيكينج": "pybedtools.bedtool.TYPE_CHECKING",
    "بايبيدتولز_سيتينجس_KEEP_تيمبفيليس": "pybedtools.settings.KEEP_TEMPFILES",
    "بايبيدتولز_هيلبيرس_بوفسيز": "pybedtools.helpers.BUFSIZE",
}

IMPORT_MODULES = ['pybedtools', 'pybedtools.bedtool', 'pybedtools.cbedtools', 'pybedtools.contrib.bigbed', 'pybedtools.contrib.bigwig', 'pybedtools.contrib.intersection_matrix', 'pybedtools.contrib.long_range_interaction', 'pybedtools.contrib.plotting', 'pybedtools.contrib.venn_maker', 'pybedtools.featurefuncs', 'pybedtools.filenames', 'pybedtools.helpers', 'pybedtools.parallel', 'pybedtools.settings', 'pybedtools.stats']
IMPORT_CHECK = r"(?<![\w.])(?:pybedtools)\."
IMPORT_STATEMENT = "import " + ", ".join(IMPORT_MODULES)

PYBEDTOOLS_HELP = [
    "# pybedtools - أدوات BED",
]

_PYBEDTOOLS_TOKEN = re.compile(
    r"(?P<dot>\.)?"
    r"(?P<word>(?!\d)[\w\u064B-\u065F\u0670]+)"
    r"(?P<open>\s*\()?"
)

USER_NAMES = set()


def _pybedtools_replace(match):
    dot = match.group("dot")
    word = match.group("word")
    open_paren = match.group("open")
    if word in USER_NAMES:
        return match.group(0)
    if dot:
        return match.group(0)
    if word in PYBEDTOOLS_CONSTS:
        return PYBEDTOOLS_CONSTS[word]
    if word in PYBEDTOOLS_FUNCS:
        return PYBEDTOOLS_FUNCS[word] + (open_paren or "")
    return match.group(0)


def PYBEDTOOLS_SUBSTITUTE(text):
    """يترجم كلمات المكتبة في نص واحد ويُرجع المترجم."""
    if not text:
        return text
    return _PYBEDTOOLS_TOKEN.sub(_pybedtools_replace, text)
