// Generates tests/data/java_hashset_order.txt (ground truth for m2_bamout::records::java_hash_set_order):
//   javac HS.java && java HS > java_hashset_order.txt      (run with OpenJDK 21; JDK <= 18 sizes the copy differently)
import java.util.*;
public class HS {
    static final class K { final int h; K(int h){this.h=h;} public int hashCode(){return h;} public boolean equals(Object o){return o instanceof K && ((K)o).h==h;} public String toString(){return ""+h;} }
    public static void main(String[] a){
        Random r = new Random(7);
        for (int n : new int[]{5, 13, 30, 100, 12, 24, 48, 11}) {
            Set<K> first = new HashSet<>();
            StringBuilder in = new StringBuilder();
            for (int i=0;i<n;i++){ int h = r.nextInt(); first.add(new K(h)); in.append(h).append(i+1<n?",":""); }
            Set<K> second = new HashSet<>(first);
            StringBuilder out = new StringBuilder();
            for (K k : second) out.append(k.h).append(",");
            System.out.println(in + " -> " + out);
        }
    }
}
