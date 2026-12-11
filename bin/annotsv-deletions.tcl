# The pinned AnnotSV release treats the first REF base as affected and
# computes deletion frameshift solely from the reference overlap. Adjust
# those two operations without changing the VCF or the installed AnnotSV.

proc og_patch_annotsv {name marker insertion} {
    set body [info body $name]
    set at [string first $marker $body]
    if {$at < 0 || [string first $marker $body [expr {$at + 1}]] >= 0} {
        error "AnnotSV procedure $name no longer has the expected deletion annotation hook"
    }
    set body [string replace $body $at [expr {$at + [string length $marker] - 1}] "$insertion\n$marker"]
    proc $name [info args $name] $body
}

proc og_changed_bases {ref alt} {
    set ref [string toupper $ref]
    set alt [string toupper $alt]
    set left 0
    set ref_end [string length $ref]
    set alt_end [string length $alt]
    while {$left < $alt_end && [string index $ref $left] eq [string index $alt $left]} {
        incr left
    }
    while {$alt_end > $left &&
           [string index $ref [expr {$ref_end - 1}]] eq [string index $alt [expr {$alt_end - 1}]]} {
        incr ref_end -1
        incr alt_end -1
    }
    return [list $left $ref_end [expr {$alt_end - $left}]]
}

rename source og_annotsv_source
proc source {args} {
    set result [uplevel 1 [list og_annotsv_source {*}$args]]
    switch -- [file tail [lindex $args end]] {
        AnnotSV-vcf.tcl {
            og_patch_annotsv ::VCFsToBED {## Case of very large DEL with NT sequences inside the REF column (=> bug, memory size)} {
            # AnnotSV abbreviates long sequence deletions as symbolic alleles.
            # Keep the resolved alleles for this record's projection only.
            set og_ref $ref
            set og_alt $alt
            set og_declared_end [regexp {(^|;)END=} $INFOcol]
            }
            og_patch_annotsv ::VCFsToBED {if {$end < $pos} {set tutu $end; set end $pos; set pos $tutu}} {
            set og_projected 0
            set og_inserted 0
            if {$svtype eq "DEL" && [regexp -nocase {^[ACGTN]+$} $og_ref] &&
                [regexp -nocase {^[ACGTN]+$} $og_alt] &&
                [string length $og_ref] > [string length $og_alt] &&
                ($end == $pos + [string length $og_ref] ||
                    ($alt eq "<DEL>" && !$og_declared_end)) &&
                ![regexp {(^|;)IMPRECISE(;|$)} $INFOcol]} {
                lassign [og_changed_bases $og_ref $og_alt] left right og_inserted
                set og_projected 1
                set end [expr {$pos + $right}]
                incr pos $left
                # Use the projected start in the same ID read by OrganizeAnnotation.
                set posVCF [expr {$pos + 1}]
                # Precise Manta calls use CI offsets for equivalent
                # placements in breakpoint homology. Keep the caller's
                # INFO and use its resolved allele span for coding overlap.
                set cipos 0,0
                set ciend 0,0
            }
            }
            og_patch_annotsv ::VCFsToBED {# Definition of g_SVLEN:} {
            if {$og_projected} {
                set ::og_annotsv_projected($AnnotSV_ID) 1
            }
            if {$og_inserted > 0} {
                set ::og_annotsv_insertions($AnnotSV_ID) $og_inserted
            }
            }
        }
        AnnotSV-write.tcl {
            og_patch_annotsv ::OrganizeAnnotation {ReplaceTextInFile $headerOutput $outputFile} {
        append headerOutput "\tOG_Projected_deletion"
            }
            og_patch_annotsv ::switchAllCoordinatesFromBEDtoVCFinLine {return $lineCompleted} {
        append lineCompleted "\t[expr {[info exists ::og_annotsv_projected($AnnotSV_ID)] ? "yes" : "no"}]"
            }
            og_patch_annotsv ::OrganizeAnnotation {# Report of the SV length} {
        if {$AnnotationMode eq "split" && $CDSl > 0 &&
            [info exists ::og_annotsv_insertions($AnnotSV_ID)]} {
            # A mixed coding/noncoding replacement does not locate its new
            # sequence within the CDS. Only a wholly coding span has a
            # known coding length change.
            set frameshift "NA"
            if {$CDSl == $SVend - $SVstart_BED} {
                set net_cds_loss [expr {$CDSl - $::og_annotsv_insertions($AnnotSV_ID)}]
                set frameshift [expr {$net_cds_loss % 3 == 0 ? "no" : "yes"}]
            }
        }
            }
        }
    }
    return $result
}

set annotator [auto_execok AnnotSV]
if {[llength $annotator] != 1} {
    error "Annotated structural variants require the pinned AnnotSV program in PATH"
}
set argv0 [lindex $annotator 0]
source $argv0
